"""ANN architecture benchmark (thread "Benchmark ANN architectures on COVLOOP data", 2026-12-12).

Every family maps the same inputs to the same quantity so that the losses, the scorer and (later) the C plug-in
treat them alike:

  inputs   xs = standardised [T, shifted Box-Cox(Y)] (23), ls = standardised log10(dt) (1)  -- as chemmanifold.moe
  output   Rs = substep-mean rate R = dY/dt in GLOBAL standardised units (R - R_mu) / R_sd   -- as chemmanifold.moe

A family's core network returns a raw tensor; the output form ("head") turns it into Rs:

  rate   (O3)  raw = Rs                                             (current MoE: dY = dt R)
  dy     (O2)  raw = standardised dY, R = dY / dt
  state  (O1)  raw = Box-Cox increment of Y(t+dt) in units of its training spread; Y(t+dt) = invBC(BC(Y) + raw sd)
  xstate       raw = increment of the standardised Box-Cox features (neural-ODE / latent-ODE cores integrate there)

Because everything ends in Rs, the one-step losses of the frozen D6 recipe (moe._StateLoss, _HrrLoss, _Projector
element penalty, _RolloutLoss) are reused unchanged: w_rate 1, w_state 0.05 (rel), w_hrr 20, w_elem 10, rollout 0.1.

Training data: physics-exploration pairs only (javier-methodology); the loader refuses CFD/DI pairs.
"""

import copy
import json
import math
import os
import time
from dataclasses import dataclass, asdict, field

import numpy as np

from .moe import (BC_FLOOR, BC_LAMBDA, raw_features, project_elements, _StateLoss, _HrrLoss, _Projector, _NoxLoss,
                  _RolloutLoss, _torch)

torch = _torch()
nn = torch.nn

FAMILIES = ["mlp", "resfilm", "pgmoe", "deeponet", "node", "latent", "kan", "fourier", "transformer", "hetero",
            "wide", "ssfilm"]
FORMS = ["rate", "dy", "state"]
DEFAULT_FORM = {"node": "xstate", "latent": "xstate"}


@dataclass
class BenchConfig:
    family: str = "mlp"
    form: str = ""                  # "" = family default (rate, or xstate for ODE cores)
    seed: int = 0
    threads: int = 2
    epochs: int = 30
    batch: int = 256
    lr: float = 1e-3
    weight_decay: float = 1e-5
    time_cap_h: float = 3.0         # stop after the epoch that crosses this wall time
    val_share: float = 0.05         # held-out share of the TRAINING file for early stopping (the scorer has its own)
    w_rate: float = 1.0
    w_state: float = 0.05
    state_mode: str = "rel"
    state_floor: float = 1e-8
    rel_eps: float = 0.01
    w_neg: float = 1.0
    w_hrr: float = 20.0
    hrr_eps: float = 0.01
    hrr_tail: float = 0.0
    w_elem: float = 10.0
    w_rollout: float = 0.1
    w_nox: float = 0.0              # ANNBENCH S7b: one-step NOx loss of the MoE recipe (moe._NoxLoss), 0 = off
    nox_tmin: float = 1500.0
    nox_eps: float = 0.05
    rollout_start: float = 0.10
    rollout_every: int = 25
    rollout_batch: int = 32
    T_frozen: float = 450.0
    dt_min: float = 1e-6
    dt_max: float = 1e-3
    n_sub: int = 4                  # RK4 substeps of the ODE cores
    width: float = 1.0              # ANNBENCH S10: multiplier of the hidden widths of build_core (1 = S3 sizes)
    plateau_epochs: int = 0         # S10 early stop: stop when best val did not improve by more than plateau_tol
    plateau_tol: float = 0.005      #  (relative) over the last plateau_epochs epochs; 0 = off (S3 behaviour)
    div_guard: bool = False         # S10 amendment: val non-finite or > best + 9|best| -> reload best, halve lr
    elem_head: bool = False         # exact element conservation: fixed linear projection of R onto A R = 0 (net output)
    smoke: bool = False
    species: list = field(default_factory=list)


# ---------------------------------------------------------------------------------------------------- cores

def _mlp(n_in, hidden, n_out, n_layers, act=nn.SiLU):
    L, d = [], n_in
    for _ in range(n_layers):
        L += [nn.Linear(d, hidden), act()]
        d = hidden
    L.append(nn.Linear(d, n_out))
    return nn.Sequential(*L)


class MLP(nn.Module):
    def __init__(self, S, hidden=256, layers=4):
        super().__init__()
        self.f = _mlp(S + 2, hidden, S, layers)

    def forward(self, xs, ls):
        return self.f(torch.cat([xs, ls], -1))


class Hetero(nn.Module):
    """MLP with a mean and a log-variance per species (Gaussian NLL on the rate term; variance = trust signal)."""

    def __init__(self, S, hidden=256, layers=4):
        super().__init__()
        self.S = S
        self.f = _mlp(S + 2, hidden, 2 * S, layers)

    def forward(self, xs, ls):
        o = self.f(torch.cat([xs, ls], -1))
        self.logvar = torch.clamp(o[:, self.S:], -12.0, 6.0)
        return o[:, :self.S]


class FiLMBlock(nn.Module):
    def __init__(self, h, n_ctx):
        super().__init__()
        self.film = nn.Linear(n_ctx, 2 * h)
        self.l1, self.l2, self.norm, self.act = nn.Linear(h, h), nn.Linear(h, h), nn.LayerNorm(h), nn.SiLU()

    def forward(self, h, c):
        g, b = self.film(c).chunk(2, -1)
        u = self.act(self.norm(self.l1(h))) * (1.0 + g) + b
        return h + self.act(self.l2(u))


class ResFiLM(nn.Module):
    """Residual network whose blocks are modulated by log dt (FiLM), as models.ResNetFiLM."""

    def __init__(self, S, hidden=192, blocks=3):
        super().__init__()
        self.inp = nn.Linear(S + 2, hidden)
        self.blocks = nn.ModuleList([FiLMBlock(hidden, 1) for _ in range(blocks)])
        self.out, self.act = nn.Linear(hidden, S), nn.SiLU()

    def forward(self, xs, ls):
        h = self.act(self.inp(torch.cat([xs, ls], -1)))
        for b in self.blocks:
            h = b(h, ls)
        return self.out(h)


class GroupLinear(nn.Module):
    """G independent linear layers evaluated together: (G, N, n_in) -> (G, N, n_out); nn.Linear initialisation each."""

    def __init__(self, G, n_in, n_out):
        super().__init__()
        self.weight = nn.Parameter(torch.empty(G, n_out, n_in))
        self.bias = nn.Parameter(torch.empty(G, 1, n_out))
        lim = 1.0 / math.sqrt(n_in)
        nn.init.uniform_(self.weight, -lim, lim), nn.init.uniform_(self.bias, -lim, lim)

    def forward(self, x):
        return torch.baddbmm(self.bias, x, self.weight.transpose(1, 2))


class SingleSpeciesFiLM(nn.Module):
    """One small ResFiLM per species: S networks that share no parameter, each with all inputs and ONE output.

    Same maths as ResFiLM (input layer, dt-FiLM residual blocks with LayerNorm, linear output), stacked along a group
    dimension only for speed. hidden 79 x 3 blocks x 22 species = 910,734 parameters (ResFiLM at width 2: 912,022).
    """

    def __init__(self, S, hidden=79, blocks=3):
        super().__init__()
        self.S, self.h, self.nb = S, hidden, blocks
        self.inp = GroupLinear(S, S + 2, hidden)
        self.film = nn.ModuleList([GroupLinear(S, 1, 2 * hidden) for _ in range(blocks)])
        self.l1 = nn.ModuleList([GroupLinear(S, hidden, hidden) for _ in range(blocks)])
        self.l2 = nn.ModuleList([GroupLinear(S, hidden, hidden) for _ in range(blocks)])
        self.lnw = nn.ParameterList([nn.Parameter(torch.ones(S, 1, hidden)) for _ in range(blocks)])
        self.lnb = nn.ParameterList([nn.Parameter(torch.zeros(S, 1, hidden)) for _ in range(blocks)])
        self.out, self.act = GroupLinear(S, hidden, 1), nn.SiLU()

    def forward(self, xs, ls):
        G = self.S
        c = ls[None].expand(G, -1, -1)
        h = self.act(self.inp(torch.cat([xs, ls], -1)[None].expand(G, -1, -1)))
        for i in range(self.nb):
            g, b = self.film[i](c).chunk(2, -1)
            n = nn.functional.layer_norm(self.l1[i](h), (self.h,), eps=1e-5) * self.lnw[i] + self.lnb[i]
            h = h + self.act(self.l2[i](self.act(n) * (1.0 + g) + b))
        return self.out(h).squeeze(-1).T


class PhysGatedMoE(nn.Module):
    """Experts blended by a fixed smooth partition of unity in temperature (no learned router, no K-means)."""

    def __init__(self, S, K=6, hidden=128, layers=3, centres=None):
        super().__init__()
        self.experts = nn.ModuleList([_mlp(S + 2, hidden, S, layers) for _ in range(K)])
        c = torch.linspace(-1.5, 1.5, K) if centres is None else torch.as_tensor(centres, dtype=torch.float64)
        self.register_buffer("c", c.double())
        self.w = float((c[1] - c[0]).abs()) if K > 1 else 1.0

    def forward(self, xs, ls):
        g = torch.softmax(-((xs[:, :1] - self.c) / self.w) ** 2, -1)
        h = torch.cat([xs, ls], -1)
        return sum(g[:, k:k + 1] * e(h) for k, e in enumerate(self.experts))


class DeepONet(nn.Module):
    """Branch net on the state, trunk net on log dt; output_s = sum_p B_sp(x) T_p(dt) + b_s."""

    def __init__(self, S, p=32, hidden=256, layers=3):
        super().__init__()
        self.S, self.p = S, p
        self.branch = _mlp(S + 1, hidden, S * p, layers)
        self.trunk = _mlp(1, 64, p, 2)
        self.bias = nn.Parameter(torch.zeros(S))

    def forward(self, xs, ls):
        B = self.branch(xs).view(-1, self.S, self.p)
        return torch.einsum("nsp,np->ns", B, self.trunk(ls)) / math.sqrt(self.p) + self.bias


def _rk4(f, x, h, n):
    for _ in range(n):
        k1 = f(x); k2 = f(x + 0.5 * h * k1); k3 = f(x + 0.5 * h * k2); k4 = f(x + h * k3)
        x = x + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
    return x


class NeuralODE(nn.Module):
    """Learned autonomous field dx/dtau = g(x) in the standardised feature space (tau = dt / dt_max), RK4.

    dt enters only as integration time (no dt input), so the dt dependence is exact by construction.
    Returns the species-feature increment (form "xstate").
    """

    def __init__(self, S, hidden=192, layers=3, n_sub=4, ldt=(0.0, 1.0), dt_max=1e-3):
        super().__init__()
        self.g = _mlp(S + 1, hidden, S + 1, layers)
        self.logk = nn.Parameter(torch.zeros(S + 1))
        self.n_sub, self.ldt, self.dt_max = n_sub, ldt, dt_max
        nn.init.normal_(self.g[-1].weight, std=1e-3), nn.init.zeros_(self.g[-1].bias)

    def forward(self, xs, ls):
        tau = 10.0 ** (ls * self.ldt[1] + self.ldt[0]) / self.dt_max
        f = lambda x: self.g(x) * torch.exp(self.logk)
        x1 = _rk4(f, xs, tau / self.n_sub, self.n_sub)
        return (x1 - xs)[:, 1:]


class LatentODE(nn.Module):
    """Encoder to d latent variables, latent field integrated with RK4, decoder; returns dec(z1) - dec(z0)."""

    def __init__(self, S, d=8, hidden=128, n_sub=4, ldt=(0.0, 1.0), dt_max=1e-3):
        super().__init__()
        self.enc = _mlp(S + 1, hidden, d, 2)
        self.field = _mlp(d, hidden, d, 2)
        self.dec = _mlp(d, hidden, S, 2)
        self.logk = nn.Parameter(torch.zeros(d))
        self.n_sub, self.ldt, self.dt_max = n_sub, ldt, dt_max
        nn.init.normal_(self.field[-1].weight, std=1e-3), nn.init.zeros_(self.field[-1].bias)

    def forward(self, xs, ls):
        tau = 10.0 ** (ls * self.ldt[1] + self.ldt[0]) / self.dt_max
        z0 = self.enc(xs)
        z1 = _rk4(lambda z: self.field(z) * torch.exp(self.logk), z0, tau / self.n_sub, self.n_sub)
        return self.dec(z1) - self.dec(z0)


class KANLayer(nn.Module):
    """Kolmogorov-Arnold layer with Gaussian RBF bases on a fixed grid (FastKAN form) + SiLU base branch."""

    def __init__(self, n_in, n_out, G=8, lo=-3.0, hi=3.0):
        super().__init__()
        self.register_buffer("grid", torch.linspace(lo, hi, G).double())
        self.h = (hi - lo) / (G - 1)
        self.norm = nn.LayerNorm(n_in)
        self.spline = nn.Linear(n_in * G, n_out)
        self.base = nn.Linear(n_in, n_out)

    def forward(self, x):
        z = self.norm(x)
        phi = torch.exp(-((z[..., None] - self.grid) / self.h) ** 2).flatten(-2)
        return self.spline(phi) + self.base(nn.functional.silu(x))


class KAN(nn.Module):
    def __init__(self, S, hidden=96, G=8):
        super().__init__()
        self.l = nn.ModuleList([KANLayer(S + 2, hidden, G), KANLayer(hidden, hidden, G)])
        self.out = nn.Linear(hidden, S)

    def forward(self, xs, ls):
        h = torch.cat([xs, ls], -1)
        for l in self.l:
            h = l(h)
        return self.out(h)


class FourierMLP(nn.Module):
    """Random Fourier features (fixed Gaussian matrix, sigma 0.5) concatenated with the raw inputs, then an MLP."""

    def __init__(self, S, m=96, sigma=0.5, hidden=256, layers=3, seed=0):
        super().__init__()
        g = torch.Generator().manual_seed(seed)
        self.register_buffer("B", (torch.randn(S + 2, m, generator=g) * sigma).double())
        self.f = _mlp(S + 2 + 2 * m, hidden, S, layers)

    def forward(self, xs, ls):
        x = torch.cat([xs, ls], -1)
        p = 2 * math.pi * x @ self.B
        return self.f(torch.cat([x, torch.sin(p), torch.cos(p)], -1))


class SpeciesTransformer(nn.Module):
    """One token per input (T, 22 species, dt): value x w_i + e_i, 2 encoder layers, species tokens -> outputs."""

    def __init__(self, S, d=32, heads=4, layers=2):
        super().__init__()
        n = S + 2
        self.w = nn.Parameter(torch.randn(n, d) * 0.1)
        self.e = nn.Parameter(torch.randn(n, d) * 0.1)
        L = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout=0.0, batch_first=True, activation="gelu")
        self.enc = nn.TransformerEncoder(L, layers, enable_nested_tensor=False)
        self.out = nn.Linear(d, 1)

    def forward(self, xs, ls):
        x = torch.cat([xs, ls], -1)
        h = self.enc(x[..., None] * self.w + self.e)
        return self.out(h[:, 1:-1]).squeeze(-1)


def build_core(cfg, S, consts):
    f, sm = cfg.family, cfg.smoke
    w = float(getattr(cfg, "width", 1.0) or 1.0)
    if w != 1.0:
        return _build_core_w(cfg, S, consts, w)
    ldt = (consts["ldt_mu"], consts["ldt_sd"])
    if f == "mlp":
        return MLP(S, 32 if sm else 256, 2 if sm else 4)
    if f == "wide":
        return MLP(S, 64 if sm else 4096, 1)
    if f == "hetero":
        return Hetero(S, 32 if sm else 256, 2 if sm else 4)
    if f == "resfilm":
        return ResFiLM(S, 32 if sm else 192, 1 if sm else 3)
    if f == "ssfilm":
        return SingleSpeciesFiLM(S, 8 if sm else 79, 1 if sm else 3)
    if f == "pgmoe":
        return PhysGatedMoE(S, 2 if sm else 6, 16 if sm else 128, 2 if sm else 3, consts.get("pg_centres"))
    if f == "deeponet":
        return DeepONet(S, 8 if sm else 32, 32 if sm else 256, 2 if sm else 3)
    if f == "node":
        return NeuralODE(S, 32 if sm else 256, 2 if sm else 3, cfg.n_sub, ldt, cfg.dt_max)
    if f == "latent":
        return LatentODE(S, 8, 32 if sm else 192, cfg.n_sub, ldt, cfg.dt_max)
    if f == "kan":
        return KAN(S, 16 if sm else 128, 4 if sm else 8)
    if f == "fourier":
        return FourierMLP(S, 16 if sm else 96, 0.5, 32 if sm else 256, 2 if sm else 3, cfg.seed)
    if f == "transformer":
        return SpeciesTransformer(S, 8 if sm else 32, 2 if sm else 4, 1 if sm else 2)
    raise ValueError(f"unknown family {f}")


def _build_core_w(cfg, S, consts, w):
    """S10 width sweep: the S3 cores with every hidden width multiplied by w (latent dimension and depth unchanged)."""
    f, sm = cfg.family, cfg.smoke
    H = lambda h: max(4, int(round(h * w)))
    ldt = (consts["ldt_mu"], consts["ldt_sd"])
    if f == "hetero":
        return Hetero(S, H(32 if sm else 256), 2 if sm else 4)
    if f == "resfilm":
        return ResFiLM(S, H(32 if sm else 192), 1 if sm else 3)
    if f == "deeponet":
        return DeepONet(S, 8 if sm else 32, H(32 if sm else 256), 2 if sm else 3)
    if f == "node":
        return NeuralODE(S, H(32 if sm else 256), 2 if sm else 3, cfg.n_sub, ldt, cfg.dt_max)
    if f == "latent":
        return LatentODE(S, 8, H(32 if sm else 192), cfg.n_sub, ldt, cfg.dt_max)
    if f == "ssfilm":
        return SingleSpeciesFiLM(S, H(8 if sm else 79), 1 if sm else 3)
    if f == "mlp":
        return MLP(S, H(32 if sm else 256), 2 if sm else 4)
    raise ValueError(f"no width option for family {f}")


# ---------------------------------------------------------------------------------------------------- head

def _bc(Y, eps=BC_FLOOR):
    return ((torch.clamp(Y, min=0.0) + eps) ** BC_LAMBDA - 1.0) / BC_LAMBDA


def _inv_bc(b, eps=BC_FLOOR):
    return torch.clamp(BC_LAMBDA * b + 1.0, min=0.0) ** (1.0 / BC_LAMBDA) - eps


class BenchNet(nn.Module):
    """core + output form -> Rs; forward returns (Rs, None, None) like the MoE torch model (rollout-loss interface)."""

    def __init__(self, core, form, consts):
        super().__init__()
        self.core, self.form = core, form
        for k in ("x_mu", "x_sd", "R_mu", "R_sd", "dY_mu", "dY_sd", "inc_sd"):
            self.register_buffer(k, torch.as_tensor(np.asarray(consts[k], float)))
        self.ldt_mu, self.ldt_sd = float(consts["ldt_mu"]), float(consts["ldt_sd"])
        P = consts.get("elem_P")
        self.register_buffer("elem_P", None if P is None else torch.as_tensor(np.asarray(P, float)))

    def _out(self, R):
        """Physical rate R -> standardised; with elem_P, R is first projected onto the element-conserving subspace."""
        if self.elem_P is not None:
            R = R @ self.elem_P.T
        return (R - self.R_mu) / self.R_sd

    def _Y_dt(self, xs, ls):
        b = xs[:, 1:] * self.x_sd[1:] + self.x_mu[1:]
        return _inv_bc(b), 10.0 ** (ls * self.ldt_sd + self.ldt_mu), b

    def forward(self, xs, ls):
        raw = self.core(xs, ls)
        if self.form == "rate":
            if self.elem_P is None:
                return raw, None, None
            return self._out(raw * self.R_sd + self.R_mu), None, None
        Y, dt, b = self._Y_dt(xs, ls)
        if self.form == "dy":
            R = (raw * self.dY_sd + self.dY_mu) / dt
        else:
            inc = raw * (self.inc_sd if self.form == "state" else self.x_sd[1:])
            R = (_inv_bc(b + inc) - Y) / dt
        return self._out(R), None, None


def element_projector(A, R_sd):
    """P = I - D A^T (A D A^T)^-1 A, D = diag(R_sd^2): the projection of a rate R onto {A R = 0} that is orthogonal in
    standardised-rate units (A = mass-based element matrix, n_el x n_species). A P = 0 exactly (to round-off)."""
    A, D = np.asarray(A, float), np.diag(np.asarray(R_sd, float) ** 2)
    return np.eye(A.shape[1]) - D @ A.T @ np.linalg.solve(A @ D @ A.T, A)


# ---------------------------------------------------------------------------------------------------- data

def load_pairs(paths, refuse_cfd=True):
    """T, Y, dt, dY, species from one or more pairs files (excluded rows dropped; CFD/DI origins refused)."""
    D = {k: [] for k in ("T", "Y", "dt", "dY")}
    species = None
    for p in paths:
        d = np.load(p, allow_pickle=True)
        if refuse_cfd and "origin" in d and any(str(o).lower() in ("cfd", "di", "shadow") for o in np.unique(d["origin"])):
            raise SystemExit(f"{p}: contains CFD/DI pairs; training data must be physics exploration only")
        keep = ~d["excluded"] if "excluded" in d else np.ones(len(d["T"]), bool)
        sp = [str(s) for s in d["species"]]
        if species is None:
            species = sp
        elif sp != species:
            raise SystemExit(f"{p}: species order differs")
        for k in D:
            D[k].append(np.asarray(d[k])[keep])
    D = {k: np.concatenate(v) for k, v in D.items()}
    D["species"] = species
    return D


def make_consts(T, Y, dt, dY, cfg):
    x = raw_features(T, Y)
    ldt = np.log10(dt)
    R = dY / dt[:, None]
    bc0 = ((np.maximum(Y, 0) + BC_FLOOR) ** BC_LAMBDA - 1) / BC_LAMBDA
    bc1 = ((np.maximum(Y + dY, 0) + BC_FLOOR) ** BC_LAMBDA - 1) / BC_LAMBDA
    sd = lambda a: np.where(a.std(0) > 0, a.std(0), 1.0)
    c = {"x_mu": x.mean(0), "x_sd": sd(x), "ldt_mu": float(ldt.mean()), "ldt_sd": float(max(ldt.std(), 1e-6)),
         "R_mu": R.mean(0), "R_sd": sd(R), "dY_mu": dY.mean(0), "dY_sd": sd(dY), "inc_sd": sd(bc1 - bc0)}
    Ts = (np.asarray(T) - c["x_mu"][0]) / c["x_sd"][0]
    c["pg_centres"] = np.quantile(Ts, np.linspace(0.05, 0.95, 6))
    return c


# ---------------------------------------------------------------------------------------------------- model

class BenchSurrogate:
    """Train / save / load / predict one benchmark model."""

    def __init__(self, cfg: BenchConfig, consts=None):
        self.cfg, self.consts = cfg, consts
        self.loss_mask = None

    # attributes read by the reused moe loss classes
    def _alias(self):
        c = self.consts
        self.x_mu, self.x_sd, self.R_mu, self.R_sd = c["x_mu"], c["x_sd"], c["R_mu"], c["R_sd"]
        self.ldt_mu, self.ldt_sd = c["ldt_mu"], c["ldt_sd"]

    def build(self, S):
        c = self.cfg
        form = c.form or DEFAULT_FORM.get(c.family, "rate")
        c.form = form
        self.net = BenchNet(build_core(c, S, self.consts), form, self.consts).double()
        return self.net

    def n_params(self):
        return int(sum(p.numel() for p in self.net.parameters()))

    def features(self, T, Y, dt):
        c = self.consts
        xs = (raw_features(T, Y) - c["x_mu"]) / c["x_sd"]
        return xs, ((np.log10(dt) - c["ldt_mu"]) / c["ldt_sd"])[:, None]

    def fit(self, T, Y, dt, dY, segments=None, thermo=None, log=print):
        c = self.cfg
        torch.manual_seed(c.seed), np.random.seed(c.seed)
        torch.set_num_threads(c.threads)
        N, S = Y.shape
        self.consts = make_consts(T, Y, dt, dY, c)
        if c.elem_head:
            if thermo is None:
                raise ValueError("elem_head needs thermo (element matrix)")
            A = np.asarray(thermo.proj.A.detach().cpu().numpy() if hasattr(thermo.proj.A, "detach") else thermo.proj.A)
            self.consts["elem_P"] = element_projector(A, self.consts["R_sd"])
            log(f"[bench] element head on: |A P| max {np.abs(A @ self.consts['elem_P']).max():.2e}")
        self._alias()
        net = self.build(S)
        log(f"[bench] family {c.family} form {c.form}: {self.n_params()} parameters, {N} pairs")
        xs, ls = self.features(T, Y, dt)
        Rs = (dY / dt[:, None] - self.R_mu) / self.R_sd
        tx, tl, tR = (torch.as_tensor(a) for a in (xs, ls, Rs))
        rng = np.random.default_rng(c.seed + 7)
        perm = rng.permutation(N)
        nv = int(c.val_share * N)
        iv, it = torch.as_tensor(perm[:nv]), torch.as_tensor(perm[nv:])
        sl = _StateLoss(self, Y, dt, dY, c) if c.w_state > 0 else None
        hl = _HrrLoss(self, T, Y, dt, dY, thermo, c) if (c.w_hrr > 0 and thermo is not None) else None
        pj = _Projector(self, Y, dt, thermo) if (c.w_elem > 0 and thermo is not None) else None
        nl = _NoxLoss(self, T, dt, dY, list(c.species), c) if c.w_nox > 0 else None
        if nl is not None:
            log(f"[bench] one-step NOx loss, weight {c.w_nox}, T > {c.nox_tmin} K ({nl.n_hot} pairs), eps {c.nox_eps}")
        roll = None
        if segments is not None and thermo is not None and c.w_rollout > 0 and len(segments["T0"]):
            roll = _RolloutLoss(net, segments, thermo, self, c)
            log(f"[bench] rollout loss on {len(segments['T0'])} segments x {roll.n} steps, weight {c.w_rollout}")
        hetero = c.family == "hetero"

        def losses(i, train=True):
            out, _, _ = net(tx[i], tl[i])
            err = out - tR[i]
            if hetero:
                lv = net.core.logvar
                l_glob = (0.5 * (err ** 2 * torch.exp(-lv) + lv)).mean()
            else:
                l_glob = (err ** 2).mean()
            terms = {"glob": l_glob}
            if sl is not None:
                terms["state"] = sl(i, out)
            if hl is not None:
                terms["hrr"] = hl(i, out)
            if pj is not None:
                terms["elem"] = pj.elem(i, out)
            if nl is not None:
                terms["nox"] = nl(i, out)
            tot = (c.w_rate * l_glob + c.w_state * terms.get("state", 0.0) + c.w_hrr * terms.get("hrr", 0.0)
                   + c.w_elem * terms.get("elem", 0.0))
            if nl is not None:
                tot = tot + c.w_nox * terms["nox"]
            return tot, terms

        opt = torch.optim.AdamW(net.parameters(), lr=c.lr, weight_decay=c.weight_decay)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, max(c.epochs, 1))
        t0, nb = time.time(), 0
        best = (np.inf, None, 0)
        init_state = copy.deepcopy(net.state_dict()) if getattr(c, "div_guard", False) else None
        hist = {"epochs": []}
        l_roll = torch.zeros(())
        for ep in range(c.epochs):
            net.train()
            use_roll = roll is not None and ep >= int(c.rollout_start * c.epochs)
            run, nrun = 0.0, 0
            for j in it[torch.randperm(len(it))].split(c.batch):
                nb += 1
                opt.zero_grad()
                loss, _ = losses(j)
                if use_roll and nb % c.rollout_every == 0:
                    l_roll = roll()
                    if torch.isfinite(l_roll):
                        loss = loss + c.w_rollout * l_roll
                if not torch.isfinite(loss):
                    continue
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
                run += loss.item(); nrun += 1
            sched.step()
            net.eval()
            with torch.no_grad():
                vt, vterms = 0.0, {}
                for j in iv.split(4096):
                    l, tm = losses(j, False)
                    vt += l.item() * len(j)
                    for k, v in tm.items():
                        vterms[k] = vterms.get(k, 0.0) + float(v) * len(j)
                vt /= max(len(iv), 1)
                vterms = {k: v / max(len(iv), 1) for k, v in vterms.items()}
            if np.isfinite(vt) and vt < best[0]:
                best = (vt, copy.deepcopy(net.state_dict()), ep + 1)
            elif getattr(c, "div_guard", False) and (
                    not np.isfinite(vt) or vt > best[0] + 9.0 * abs(best[0])):
                net.load_state_dict(best[1] if best[1] is not None else init_state)
                opt.state.clear()
                for g in opt.param_groups:
                    g["lr"] *= 0.5
                sched.base_lrs = [b * 0.5 for b in sched.base_lrs]
                hist.setdefault("guard", []).append({"epoch": ep + 1, "val": float(vt), "lr": opt.param_groups[0]["lr"]})
                log(f"[bench] divergence guard: val {vt:.4g} (best {best[0]:.4g} at epoch {best[2]}), reloaded best, "
                    f"lr -> {opt.param_groups[0]['lr']:.3g}")
            el = time.time() - t0
            hist["epochs"].append({"epoch": ep + 1, "train": run / max(nrun, 1), "val": vt, **{"val_" + k: v for k, v in vterms.items()},
                                   "roll": float(l_roll), "wall_s": el})
            log(f"[bench] epoch {ep + 1}/{c.epochs} train {run / max(nrun, 1):.4g} val {vt:.4g} "
                + " ".join(f"{k} {v:.4g}" for k, v in vterms.items()) + f" roll {float(l_roll):.4g} ({el / 60:.1f} min)")
            if el > c.time_cap_h * 3600:
                log(f"[bench] time cap {c.time_cap_h} h reached after epoch {ep + 1}")
                hist["stop"] = "time_cap"
                break
            P = int(getattr(c, "plateau_epochs", 0) or 0)
            if P > 0 and ep + 1 > P:
                vs = [e["val"] for e in hist["epochs"] if np.isfinite(e["val"])]   # non-finite epochs ignored (S10 amendment)
                b_now = min(vs) if vs else np.inf
                b_then = min(vs[:-P]) if len(vs) > P else np.nan
                if np.isfinite(b_then) and b_now > b_then - c.plateau_tol * abs(b_then):
                    log(f"[bench] plateau: best val {b_now:.4g} vs {b_then:.4g} {P} epochs ago "
                        f"(< {100 * c.plateau_tol:g} % better), stop after epoch {ep + 1}")
                    hist["stop"] = "plateau"
                    break
        if best[1] is not None:
            net.load_state_dict(best[1])
        hist.setdefault("stop", "epochs")
        hist.update({"last_epoch": len(hist["epochs"]), "best_epoch": best[2], "best_val": best[0], "train_s": time.time() - t0, "n_pairs": N,
                     "n_params": self.n_params()})
        self.history = hist
        log(f"[bench] kept epoch {best[2]} (val {best[0]:.4g}), {hist['train_s'] / 60:.1f} min")
        return self

    # --- persistence
    def save(self, d):
        os.makedirs(d, exist_ok=True)
        torch.save({"state": self.net.state_dict(), "cfg": asdict(self.cfg),
                    "consts": {k: np.asarray(v).tolist() for k, v in self.consts.items()}},
                   os.path.join(d, "bench.pt"))
        json.dump({"format": "annbench-v1", "species": self.cfg.species, "config": asdict(self.cfg),
                   "n_params": self.n_params(), "history": getattr(self, "history", {})},
                  open(os.path.join(d, "bench.json"), "w"), indent=1)

    @classmethod
    def load(cls, d, threads=1):
        ck = torch.load(os.path.join(d, "bench.pt"), weights_only=False)
        cfg = BenchConfig(**ck["cfg"])
        consts = {k: (np.asarray(v) if isinstance(v, list) else v) for k, v in ck["consts"].items()}
        s = cls(cfg, consts)
        s._alias()
        s.build(len(cfg.species))
        s.net.load_state_dict(ck["state"])
        s.net.eval()
        torch.set_num_threads(threads)
        return s

    # --- inference (numpy in, numpy out)
    def rate(self, T, Y, dt, chunk=65536):
        T, Y, dt = np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float)
        out = np.empty_like(Y)
        with torch.no_grad():
            for a in range(0, len(T), chunk):
                xs, ls = self.features(T[a:a + chunk], Y[a:a + chunk], dt[a:a + chunk])
                Rs, _, _ = self.net(torch.as_tensor(xs), torch.as_tensor(ls))
                out[a:a + chunk] = Rs.numpy() * self.R_sd + self.R_mu
        return out

    def step(self, T, Y, dt, A=None):
        T, Y, dt = np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float)
        Yn = Y.copy()
        act = T >= self.cfg.T_frozen
        if act.any():
            Yc = Y[act] + dt[act, None] * self.rate(T[act], Y[act], dt[act])
            Yn[act] = project_elements(Y[act], Yc, A) if A is not None else Yc
        return Yn, np.zeros(len(T), bool)


class MoEAdapter:
    """The COVLOOP MoE (scripts/27 output) behind the same rate/step interface."""

    def __init__(self, d):
        from .moe import CPUFastMoE
        self.f = CPUFastMoE.load(os.path.join(d, "moe.npz"))
        meta = json.load(open(os.path.join(d, "moe.json")))
        self.species = meta["species"]
        self.T_frozen = float(self.f.T_frozen)
        self.n_params = int(sum(np.asarray(v).size for k, v in self.f.a.items() if k.startswith(("e", "r_W", "r_b"))
                                and not k.startswith("e_")))

    def rate(self, T, Y, dt):
        return self.f.rate(np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float))[0]

    def step(self, T, Y, dt, A=None):
        return self.f.step(T, Y, dt, A=A)


class GBTFloor:
    """Non-ANN reference: one histogram gradient-boosted tree regressor per species on the standardised rate."""

    def __init__(self, d=None):
        if d:
            import pickle
            self.__dict__.update(pickle.load(open(os.path.join(d, "gbt.pkl"), "rb")))

    def fit(self, T, Y, dt, dY, species, seed=0, max_iter=300, log=print):
        from sklearn.ensemble import HistGradientBoostingRegressor
        cfg = BenchConfig()
        self.consts = make_consts(T, Y, dt, dY, cfg)
        self.species, self.T_frozen = species, cfg.T_frozen
        X = self._X(T, Y, dt)
        Rs = (dY / dt[:, None] - self.consts["R_mu"]) / self.consts["R_sd"]
        self.models = []
        for k in range(Y.shape[1]):
            m = HistGradientBoostingRegressor(max_iter=max_iter, learning_rate=0.1, max_leaf_nodes=63,
                                              random_state=seed, early_stopping=True, validation_fraction=0.05)
            self.models.append(m.fit(X, Rs[:, k]))
            log(f"[gbt] {species[k]}: {m.n_iter_} trees")
        return self

    def _X(self, T, Y, dt):
        c = self.consts
        return np.column_stack([(raw_features(T, Y) - c["x_mu"]) / c["x_sd"], (np.log10(dt) - c["ldt_mu"]) / c["ldt_sd"]])

    def save(self, d):
        import pickle
        os.makedirs(d, exist_ok=True)
        pickle.dump({k: v for k, v in self.__dict__.items()}, open(os.path.join(d, "gbt.pkl"), "wb"))

    def rate(self, T, Y, dt):
        X = self._X(np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float))
        Rs = np.column_stack([m.predict(X) for m in self.models])
        return Rs * self.consts["R_sd"] + self.consts["R_mu"]

    def step(self, T, Y, dt, A=None):
        T, Y, dt = np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float)
        Yn = Y.copy()
        act = T >= self.T_frozen
        if act.any():
            Yc = Y[act] + dt[act, None] * self.rate(T[act], Y[act], dt[act])
            Yn[act] = project_elements(Y[act], Yc, A) if A is not None else Yc
        return Yn, np.zeros(len(T), bool)


def load_any(d, threads=1):
    if os.path.exists(os.path.join(d, "bench.pt")):
        return BenchSurrogate.load(d, threads)
    if os.path.exists(os.path.join(d, "moe.npz")):
        return MoEAdapter(d)
    if os.path.exists(os.path.join(d, "gbt.pkl")):
        return GBTFloor(d)
    raise FileNotFoundError(f"{d}: no bench.pt, moe.npz or gbt.pkl")


# ---------------------------------------------------------------------------------------------------- C export

def write_bench_core(path, sur, mech="gri30.yaml", P_ref=101325.0):
    """Write a trained latent-ODE or ResNet-FiLM bench model as a CHEMMANIFOLD_SURROGATE v1 file (arch
    bench_latent / bench_resfilm) for fluent/udf/chemmanifold_core.c (OpenFOAM userChemStep, Fluent UDF).
    Thermo and element matrix as moe.write_core_model. Returns the element matrix A."""
    import cantera as ct
    c, k = sur.cfg, sur.consts
    if c.family == "latent" and c.form == "xstate":
        arch = "bench_latent"
    elif c.family == "resfilm" and c.form == "rate":
        arch = "bench_resfilm"
    elif c.family == "ssfilm" and c.form == "rate":       # one network per species
        arch = "bench_ssfilm"
    elif c.family == "hetero" and c.form == "rate":       # ANNBENCH S10: mean head only
        arch = "bench_hetero"
    elif c.family == "deeponet" and c.form == "rate":
        arch = "bench_deeponet"
    elif c.family == "node" and c.form == "xstate":
        arch = "bench_node"
    else:
        raise ValueError(f"no C core for family {c.family} / form {c.form}")
    species = list(c.species)
    full = ct.Solution(mech)
    gas = ct.Solution(thermo="ideal-gas", species=[full.species(s) for s in species])
    Ns, Ne = gas.n_species, gas.n_elements
    A = np.array([[gas.n_atoms(i, e) * gas.atomic_weights[e] / gas.molecular_weights[i] for i in range(Ns)]
                  for e in range(Ne)])
    lines = ["CHEMMANIFOLD_SURROGATE 1", f"S arch 1 {arch}", f"S species {Ns} " + " ".join(species),
             f"S elements {Ne} " + " ".join(gas.element_names)]

    def arr(name, v):
        v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
        lines.append(f"A {name} {v.size} " + " ".join("%.17g" % x for x in v))

    arr("n_species", Ns); arr("n_elements", Ne); arr("boxcox_lambda", BC_LAMBDA)
    arr("dt_base", np.sqrt(c.dt_min * c.dt_max)); arr("dt_min", c.dt_min); arr("dt_max", c.dt_max); arr("P_ref", P_ref)
    arr("mu_y", np.zeros(Ns)); arr("sigma_y", np.ones(Ns))
    arr("ctx_mu", [1000.0, P_ref, 0.0, -4.0]); arr("ctx_sigma", [1.0, 1e-12, 1.0, 1.0])
    arr("A", A); arr("W", gas.molecular_weights)
    arr("T_mid", [sp.thermo.coeffs[0] for sp in gas.species()])
    arr("a_lo", np.array([sp.thermo.coeffs[8:15] for sp in gas.species()]))
    arr("a_hi", np.array([sp.thermo.coeffs[1:8] for sp in gas.species()]))
    arr("bench.bc_floor", BC_FLOOR); arr("bench.ldt_mu", k["ldt_mu"]); arr("bench.ldt_sd", k["ldt_sd"])
    arr("bench.dt_max", c.dt_max); arr("bench.x_mu", k["x_mu"]); arr("bench.x_sd", k["x_sd"])
    arr("bench.R_mu", k["R_mu"]); arr("bench.R_sd", k["R_sd"]); arr("moe.T_frozen", c.T_frozen)
    if k.get("elem_P") is not None:
        arr("bench.elem_P", k["elem_P"])
    sd = {n: v.detach().numpy() for n, v in sur.net.core.state_dict().items()}
    nlin = lambda pre: len([n for n in sd if n.startswith(pre + ".") and n.endswith(".weight")])
    if arch == "bench_latent":
        arr("bench.hidden", sd["enc.0.bias"].size); arr("bench.latent", sd["enc.4.bias"].size); arr("bench.n_sub", c.n_sub)
    elif arch == "bench_hetero":
        arr("bench.hidden", sd["f.0.bias"].size); arr("bench.n_layers", nlin("f"))
    elif arch == "bench_deeponet":
        arr("bench.hidden", sd["branch.0.bias"].size); arr("bench.n_layers", nlin("branch"))
        arr("bench.p", sur.net.core.p); arr("bench.trunk_hidden", sd["trunk.0.bias"].size)
        arr("bench.trunk_layers", nlin("trunk"))
    elif arch == "bench_node":
        arr("bench.hidden", sd["g.0.bias"].size); arr("bench.n_layers", nlin("g")); arr("bench.n_sub", c.n_sub)
    elif arch == "bench_ssfilm":
        arr("bench.hidden", sur.net.core.h); arr("bench.n_blocks", sur.net.core.nb)
    else:
        arr("bench.hidden", sd["inp.bias"].size); arr("bench.n_blocks", len(sur.net.core.blocks))
    for n, v in sd.items():
        arr("bench.core." + n, v)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return A
