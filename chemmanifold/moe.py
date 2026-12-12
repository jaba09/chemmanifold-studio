"""Sparse top-2 mixture of experts with dt as input and dY as output (COVLOOP, docs/COVERAGE-LOOP-ROADMAP.md s. 7).

Design follows the 2026-11-20 Gemini draft "A C1-smooth sparse Top-2 Mixture-of-Experts chemistry integrator"
adapted to our pipeline (ARC22, 22 transported species, wide dt range):

* features   x = [T, shifted Box-Cox(Y)] (lambda 0.1, floor 1e-10), standardised; log10(dt) is a separate input
  that only the experts see (the router reads the state only, so a changing dt cannot switch experts);
* partition  Jacobian-scaled (stiffness-weighted) k-means on the standardised state, clusters sorted by mean T,
  tangential overlap buffers (d_min / d_k >= theta) and an 8-component local PCA per buffered cluster;
* gate       top-2 Hermite C1 gate: w2 = (1-u)^2 (2+u)/4, w1 = 1-w2, u = clip((z1-z2)/tau, 0, 1);
* output     each expert predicts the substep-mean rate R = dY/dt in its own local scaling; dY = dt * R;
* training   three stages (router warm start, buffered experts, joint fine tuning), CPU only;
* export     local scaling folded into the last layer; numpy (BLAS) inference with the tri-modal trust gate
  (local PCA residual, inter-expert L1 discrepancy, positivity), element projection and NASA-7 T inversion.

Training data must come from the physics exploration only (javier-methodology): never pass DI pairs from a CFD
run to `fit`. The trust gate here is also the OOD flag used by the coverage tool (scripts/25_coverage.py).
"""

from dataclasses import dataclass, field, asdict
import copy
import json

import numpy as np

BC_LAMBDA = 0.1
BC_FLOOR = 1e-10


# ----------------------------------------------------------------------------------------------- features

def shifted_boxcox(Y, lam=BC_LAMBDA, eps=BC_FLOOR):
    """Shifted Box-Cox: smooth at Y = 0 (no infinite derivative), keeps ~9 decades of dynamic range."""
    return ((np.maximum(Y, 0.0) + eps) ** lam - 1.0) / lam


def raw_features(T, Y):
    return np.column_stack([np.asarray(T, float), shifted_boxcox(np.asarray(Y, float))])


def stiffness_proxy(Y, R, T=None, dTdt=None):
    """Dimensionless stiffness weight psi (paper Eq. 5) from the data alone.

    Chemical part: max_k |R_k| / max(Y_k, 1e-11) (1/s); thermal part |dT/dt| / T when available.
    """
    chem = np.max(np.abs(R) / np.maximum(Y, 1e-11), axis=1)
    therm = 0.0 if dTdt is None else np.abs(dTdt) / np.maximum(T, 1.0)
    return np.log1p(chem * 1e-6 + 10.0 * therm * 1e-6)   # scaled to O(1) for 1 us-1 ms steps


@dataclass
class MoEConfig:
    n_experts: int = 6
    router_hidden: int = 64
    expert_hidden: int = 128
    expert_layers: int = 3
    tau_gate: float = 2.5
    theta_buf: float = 0.80
    alpha_stiff: float = 4.0
    n_pca: int = 8
    gamma_pca: float = 2.4
    pca_quantile: float = 0.995
    disc_limit: float = 0.05
    pos_limit: float = -5e-3
    dt_min: float = 1e-6
    dt_max: float = 1e-3
    T_frozen: float = 450.0
    label_smooth: float = 0.008
    epochs_router: int = 20
    epochs_expert: int = 70
    epochs_joint: int = 120
    lr_router: float = 3e-3
    lr_expert: float = 2.5e-3
    lr_joint_router: float = 4.2e-4
    lr_joint_expert: float = 1.2e-3
    batch: int = 256
    w_local: float = 0.25
    w_anchor: float = 0.05
    w_balance: float = 0.01
    local_weight_cap: float = 25.0
    # one-step loss terms: w_rate on the globally standardised rate (original), w_state on the resulting state
    # Y + dt R in the standardised Box-Cox feature space (weights small species and slow induction chemistry the
    # way the closed loop sees them; iter0 rate-only models ignited 15-60x too early in 0D). Output and C core
    # are unchanged either way.
    w_rate: float = 1.0
    w_state: float = 0.0
    state_floor: float = 1e-8       # Box-Cox floor inside the state loss (gradient bound at Y -> 0)
    w_neg: float = 1.0              # penalty on negative Y + dt R, in units of 1e-4
    state_mode: str = "abs"         # "abs": error / dataset spread of the Box-Cox state;
                                    # "rel": error / (|Box-Cox increment of this sample| + rel_eps * RMS increment
                                    #  of that species), Huber-capped. Gives slow induction steps (tiny increments,
                                    #  ~1000 closed-loop steps at 1300 K) the same weight as flame steps.
    rel_eps: float = 0.01
    w_hrr: float = 0.0              # one-step heat release -sum h_k(T) R_k, error / (|HRR| + hrr_eps * RMS HRR),
    hrr_eps: float = 0.01           #  Huber-capped (CFD HRR is a cancellation of large major-species terms; G0c)
    proj_loss: bool = False         # losses see the element-projected increment (same projection as inference/C core):
                                    #  raw increments were ~50% element-unbalanced and the projection cut CO2/H2O,
                                    #  HRR 0.98 raw -> 0.65 projected (2026-12-03)
    w_elem: float = 0.0             # penalty on the raw increment's element imbalance |A dY|^2 / (|A||dY|)^2
    w_nox: float = 0.0              # one-step NOx increment (NO + NO2 as NO-equivalent mass) in pairs with T > nox_tmin:
    nox_tmin: float = 1500.0        #  error / (|ref| + nox_eps * RMS ref of those pairs), Huber-capped, averaged over the
    nox_eps: float = 0.05           #  batch (cold pairs count 0). Coupled legs made 0.07-0.2x the ARC22 NO source (iter4b)
    hrr_tail: float = 0.0           # per-sample weight 1 + hrr_tail * |HRR| / mean|HRR| (in-sample the summed flame
                                    #  HRR was 0.70-0.82 of the label: undershoot sits in the high-HRR tail)
    w_rollout: float = 0.1          # rollout loss weight (closed-loop 24-step segments), 0 = off
                                    # (0.5 with a rollout every 2nd batch raised the one-step MSE 8-14x and cost
                                    #  ~20 min/epoch on 1.1M pairs, iter0 2026-12-02)
    rollout_start: float = 0.10     # switched on after this fraction of the joint epochs
    rollout_batch: int = 32
    rollout_every: int = 25         # one rollout mini-batch every n joint batches
    w_long: float = 0.0             # long closed-loop segments (scripts/31: ~200 steps through induction), 0 = off
    long_every: int = 25
    long_batch: int = 16
    long_val: float = 0.2           # share of long segments held out; the joint epoch with the lowest held-out long
                                    # rollout loss is kept (last-epoch models had 10-20x glob-loss spikes, round 4)
    w_relinc: float = 0.0           # E6b: per-sample relative increment error on the loss_species,
    relinc_eps: float = 1e-3        #  e = (dY_model - dY_ref) / (|dY_ref| + eps_s), eps_s = relinc_eps x median |dY_ref,s|
    band_balance: bool = False      #  over the training pairs, Huber(1); with band_balance each T band (LOG notation)
                                    #  carries equal total weight
    loss_species: list = field(default_factory=list)  # E6: rate/local/state losses only on these species (names),
                                    #  each in its own standardised units (per-species rate std); [] = all species.
                                    #  The other outputs are untrained: used only as an N-species override model.
    threads: int = 8
    seed: int = 0
    species: list = field(default_factory=list)


# ----------------------------------------------------------------------------------------------- partition

class Partition:
    """Stiffness-weighted k-means + overlap buffers + local PCA trust regions (on standardised state x~)."""

    def __init__(self, cfg: MoEConfig):
        self.cfg = cfg

    def fit(self, xs, T, psi):
        from sklearn.cluster import KMeans
        c = self.cfg
        km = KMeans(n_clusters=c.n_experts, n_init=20, random_state=c.seed)
        km.fit(xs, sample_weight=1.0 + c.alpha_stiff * psi)
        order = np.argsort([T[km.labels_ == k].mean() for k in range(c.n_experts)])
        self.centroids = km.cluster_centers_[order]
        self.labels = self.assign(xs)
        d = self.distances(xs)
        ratio = d.min(1, keepdims=True) / np.maximum(d, 1e-12)
        self.buffers = [np.where(ratio[:, k] >= c.theta_buf)[0] for k in range(c.n_experts)]
        self.pca_mean, self.pca_U, self.tau_pca = [], [], []
        for b in self.buffers:
            m = xs[b].mean(0)
            _, _, vt = np.linalg.svd(xs[b] - m, full_matrices=False)
            U = vt[: min(c.n_pca, vt.shape[0])]
            r = self._residual(xs[b], m, U)
            self.pca_mean.append(m), self.pca_U.append(U)
            self.tau_pca.append(c.gamma_pca * np.quantile(r, c.pca_quantile))
        self.pca_mean, self.tau_pca = np.array(self.pca_mean), np.array(self.tau_pca)
        self.pca_U = np.stack(self.pca_U)
        return self

    def distances(self, xs):
        return np.linalg.norm(xs[:, None, :] - self.centroids[None], axis=-1)

    def assign(self, xs):
        return self.distances(xs).argmin(1)

    @staticmethod
    def _residual(xs, m, U):
        v = xs - m
        return np.linalg.norm(v - (v @ U.T) @ U, axis=1)

    def pca_ratio(self, xs, k):
        """Residual of each row against expert k's local PCA, divided by its trust threshold (>1 = OOD)."""
        out = np.empty(len(xs))
        for kk in np.unique(k):
            i = k == kk
            out[i] = self._residual(xs[i], self.pca_mean[kk], self.pca_U[kk]) / self.tau_pca[kk]
        return out


# ----------------------------------------------------------------------------------------------- torch model

def _torch():
    import torch
    return torch


def hermite_top2(z, tau):
    """Top-2 Hermite C1 gate on router logits z (B, K): returns (w1, w2, k1, k2)."""
    torch = _torch()
    top, idx = torch.topk(z, 2, dim=-1)
    u = torch.clamp((top[:, 0] - top[:, 1]) / tau, 0.0, 1.0)
    w2 = 0.25 * (1.0 - u) ** 2 * (2.0 + u)
    return 1.0 - w2, w2, idx[:, 0], idx[:, 1]


def build_torch_model(n_feat, n_species, cfg: MoEConfig):
    torch = _torch()
    nn = torch.nn

    def expert():
        layers, d = [], n_feat + 1
        for _ in range(cfg.expert_layers):
            layers += [nn.Linear(d, cfg.expert_hidden), nn.SiLU()]
            d = cfg.expert_hidden
        layers.append(nn.Linear(d, n_species))
        return nn.Sequential(*layers)

    class Top2MoE(nn.Module):
        def __init__(self):
            super().__init__()
            self.router = nn.Sequential(nn.Linear(n_feat, cfg.router_hidden), nn.SiLU(),
                                        nn.Linear(cfg.router_hidden, cfg.n_experts))
            self.experts = nn.ModuleList([expert() for _ in range(cfg.n_experts)])
            # per-expert local -> global output scaling of the rate (fixed buffers, folded at export)
            self.register_buffer("s", torch.ones(cfg.n_experts, n_species))
            self.register_buffer("b", torch.zeros(cfg.n_experts, n_species))

        def expert_out(self, k, xs, ldt):
            """Expert k's rate prediction in GLOBAL standardised units."""
            return self.s[k] * self.experts[k](torch.cat([xs, ldt], -1)) + self.b[k]

        def forward(self, xs, ldt):
            z = self.router(xs)
            w1, w2, k1, k2 = hermite_top2(z, cfg.tau_gate)
            out = torch.zeros(xs.shape[0], self.s.shape[1], dtype=xs.dtype)
            loc = torch.zeros_like(out)
            for k in range(cfg.n_experts):
                for w, kk in ((w1, k1), (w2, k2)):
                    i = (kk == k) & (w > 0)
                    if i.any():
                        e = self.experts[k](torch.cat([xs[i], ldt[i]], -1))
                        out[i] += w[i, None] * (self.s[k] * e + self.b[k])
                        loc[i] += w[i, None] * e
            return out, z, (w1, w2, k1, k2)

    return Top2MoE()


# ----------------------------------------------------------------------------------------------- state loss

def _cmean(e, mask):
    """Mean of a (batch, species) loss over the batch and the masked species (all species if mask is None)."""
    return e.mean() if mask is None else (e * mask).sum(-1).mean() / mask.sum()


class _StateLoss:
    """One-step error of Y + dt R against Y + dY in the standardised Box-Cox space (+ negativity penalty)."""

    def __init__(self, sur, Y, dt, dY, cfg):
        torch = _torch()
        self.torch, self.c = torch, cfg
        self.Y, self.dt = torch.as_tensor(Y), torch.as_tensor(dt)[:, None]
        self.R_mu, self.R_sd = torch.as_tensor(sur.R_mu), torch.as_tensor(sur.R_sd)
        self.sd = torch.as_tensor(sur.x_sd[1:])
        self.mask = getattr(sur, "loss_mask", None)
        self.ref = self.bc(self.Y + torch.as_tensor(dY))
        if cfg.state_mode == "rel":
            inc = (self.ref - self.bc(self.Y)).abs()
            self.scale = (inc + cfg.rel_eps * inc.pow(2).mean(0).sqrt()).float()
            del inc

    def bc(self, Y):
        lam, eps = BC_LAMBDA, self.c.state_floor
        return ((self.torch.clamp(Y, min=0.0) + eps) ** lam - 1.0) / lam

    def __call__(self, idx, Rs_pred):
        """idx: sample indices; Rs_pred: predicted rate in GLOBAL standardised units."""
        torch = self.torch
        Yn = self.Y[idx] + self.dt[idx] * (Rs_pred * self.R_sd + self.R_mu)
        if self.c.state_mode == "rel":
            r = (self.bc(Yn) - self.ref[idx]) / self.scale[idx]
            err = torch.where(r.abs() < 1.0, r ** 2, 2.0 * r.abs() - 1.0)      # Huber, delta 1
        else:
            err = ((self.bc(Yn) - self.ref[idx]) / self.sd) ** 2
        neg = (torch.relu(-Yn) * 1e4) ** 2
        return _cmean(err, self.mask) + self.c.w_neg * _cmean(neg, self.mask)


T_BANDS = np.array([300, 450, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2400.0])


def band_weights(T):
    """Per-pair weights (mean 1) so that each T band of T_BANDS carries equal total weight (pairs outside 300-2400 K
    count in the edge bands; empty bands are skipped)."""
    b = np.clip(np.searchsorted(T_BANDS, np.asarray(T, float), side="right") - 1, 0, len(T_BANDS) - 2)
    n = np.bincount(b, minlength=len(T_BANDS) - 1).astype(float)
    w = 1.0 / n[b]
    return w * len(w) / w.sum()


class _RelIncLoss:
    """E6b: Huber(1) of the per-sample relative increment error on the masked species, optionally band-balanced."""

    def __init__(self, sur, T, dt, dY, cfg, log=print):
        torch = _torch()
        self.torch = torch
        self.R_mu, self.R_sd = torch.as_tensor(sur.R_mu), torch.as_tensor(sur.R_sd)
        self.k = [list(cfg.species).index(n) for n in cfg.loss_species] if cfg.loss_species else list(range(dY.shape[1]))
        d = np.asarray(dY, float)[:, self.k]
        med = np.median(np.abs(d), 0)
        self.eps = cfg.relinc_eps * med
        log(f"[moe] relative increment loss on {[cfg.species[k] for k in self.k]}, eps_s = {cfg.relinc_eps} x median |dY| "
            f"= {np.array2string(self.eps, precision=3)}")
        if (self.eps <= 0).any():
            raise ValueError("relinc: median |dY| is 0 for some species (eps_s would be 0)")
        self.dY = torch.as_tensor(d)
        self.scale = torch.as_tensor(np.abs(d) + self.eps)
        self.dt = torch.as_tensor(np.asarray(dt, float))[:, None]
        self.w = torch.as_tensor(band_weights(T) if cfg.band_balance else np.ones(len(T)))
        if cfg.band_balance:
            b = np.clip(np.searchsorted(T_BANDS, np.asarray(T, float), side="right") - 1, 0, len(T_BANDS) - 2)
            log(f"[moe] band-balanced weights, pairs per band {np.bincount(b, minlength=len(T_BANDS) - 1).tolist()}")

    def __call__(self, idx, Rs_pred):
        torch = self.torch
        R = Rs_pred[:, self.k] * self.R_sd[self.k] + self.R_mu[self.k]
        e = (R * self.dt[idx] - self.dY[idx]) / self.scale[idx]
        h = torch.where(e.abs() < 1.0, 0.5 * e ** 2, e.abs() - 0.5).mean(-1)
        w = self.w[idx]
        return (w * h).sum() / w.sum()


class _Projector:
    """Projected increment in global standardised rate units, and the raw element-imbalance penalty."""

    def __init__(self, sur, Y, dt, thermo):
        torch = _torch()
        self.torch, self.proj = torch, thermo.proj
        self.Y = torch.as_tensor(np.asarray(Y, float))
        self.dt = torch.as_tensor(np.asarray(dt, float))[:, None]
        self.R_mu, self.R_sd = torch.as_tensor(sur.R_mu), torch.as_tensor(sur.R_sd)
        self.A = self.proj.A
        self.Aabs = self.A.abs()

    def __call__(self, idx, Rs_pred):
        Y0, dt = self.Y[idx], self.dt[idx]
        R = Rs_pred.double() * self.R_sd + self.R_mu
        Yn = self.proj(Y0, Y0 + dt * R)
        return (((Yn - Y0) / dt - self.R_mu) / self.R_sd).to(Rs_pred.dtype)

    def elem(self, idx, Rs_pred):
        R = Rs_pred.double() * self.R_sd + self.R_mu
        num = (R @ self.A.T).pow(2).sum(-1)
        den = (R.abs() @ self.Aabs.T).pow(2).sum(-1) + 1e-30
        return (num / den).mean().to(Rs_pred.dtype)


class _HrrLoss:
    """One-step heat release of the predicted rate against the reference, relative per sample (Huber)."""

    def __init__(self, sur, T, Y, dt, dY, thermo, cfg):
        torch = _torch()
        self.torch = torch
        self.R_mu, self.R_sd = torch.as_tensor(sur.R_mu), torch.as_tensor(sur.R_sd)
        Tt = torch.as_tensor(np.asarray(T, float))
        R = torch.as_tensor(np.asarray(dY, float)) / torch.as_tensor(np.asarray(dt, float))[:, None]
        hs = []
        for c0 in range(0, len(Tt), 200000):
            _, h = thermo.nasa.species_cp_h(Tt[c0:c0 + 200000])
            hs.append(h.float())
        self.h = torch.cat(hs)
        ref = -(self.h.double() * R).sum(-1)
        self.ref = ref.float()
        self.scale = (ref.abs() + cfg.hrr_eps * ref.pow(2).mean().sqrt()).float()
        self.w = (1.0 + cfg.hrr_tail * ref.abs() / ref.abs().mean()).float()

    def __call__(self, idx, Rs_pred):
        torch = self.torch
        R = Rs_pred * self.R_sd + self.R_mu
        q = -(self.h[idx] * R).sum(-1)
        r = (q - self.ref[idx]) / self.scale[idx]
        hub = torch.where(r.abs() < 1.0, r ** 2, 2.0 * r.abs() - 1.0)
        w = self.w[idx]
        return (w * hub).sum() / w.sum()


class _NoxLoss:
    """One-step NOx (NO + 30/46 NO2) rate of the prediction against the reference in hot pairs, relative (Huber)."""

    def __init__(self, sur, T, dt, dY, species, cfg):
        torch = _torch()
        self.torch = torch
        self.R_mu, self.R_sd = torch.as_tensor(sur.R_mu), torch.as_tensor(sur.R_sd)
        self.k = [species.index("NO"), species.index("NO2")]
        self.f = 30.006 / 46.005
        R = np.asarray(dY, float)[:, self.k] / np.asarray(dt, float)[:, None]
        ref = R[:, 0] + self.f * R[:, 1]
        hot = np.asarray(T, float) > cfg.nox_tmin
        rms = np.sqrt(np.mean(ref[hot] ** 2)) if hot.any() else 1.0
        self.ref = torch.as_tensor(ref)
        self.scale = torch.as_tensor(np.abs(ref) + cfg.nox_eps * rms)
        self.hot = torch.as_tensor(hot.astype(float))
        self.n_hot = int(hot.sum())

    def __call__(self, idx, Rs_pred):
        R = Rs_pred[:, self.k] * self.R_sd[self.k] + self.R_mu[self.k]
        q = R[:, 0] + self.f * R[:, 1]
        r = (q - self.ref[idx]) / self.scale[idx]
        hub = self.torch.where(r.abs() < 1.0, r ** 2, 2.0 * r.abs() - 1.0)
        return (self.hot[idx] * hub).mean()


# ----------------------------------------------------------------------------------------------- rollout loss

class RolloutThermo:
    """NASA-7 T inversion and element projection (torch, float64) for the model's species list."""

    def __init__(self, species, mech):
        import cantera as ct
        from chemmanifold.physics import NasaTemperatureSolver, NullSpaceProjection
        gas = ct.Solution(mech)
        idx = [gas.species_index(s) for s in species]
        co = np.array([gas.species(k).thermo.coeffs for k in idx])          # [Tmid, a_hi(7), a_lo(7)]
        W = gas.molecular_weights[idx]
        self.nasa = NasaTemperatureSolver(W, co[:, 0], co[:, 8:15], co[:, 1:8], n_iter=4)
        A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx]
                      for e in range(gas.n_elements)])
        self.proj = NullSpaceProjection(A[np.abs(A).sum(1) > 0])


class _RolloutLoss:
    """Closed-loop multi-step loss on reference segments (same step as the C core: Y + dt R, project, T)."""

    def __init__(self, model, seg, thermo, sur, cfg, batch=None):
        torch = _torch()
        self.torch, self.model, self.th, self.cfg = torch, model, thermo, cfg
        self.batch = batch or cfg.rollout_batch
        f = lambda a: torch.as_tensor(np.asarray(a, float))
        self.T0, self.Y0, self.dt = f(seg["T0"]), f(seg["Y0"]), f(seg["dt"])
        self.Tref, self.Yref = f(seg["Tref"]), f(seg["Yref"])
        self.n = self.Tref.shape[1]
        self.x_mu, self.x_sd = f(sur.x_mu), f(sur.x_sd)
        self.R_mu, self.R_sd = f(sur.R_mu), f(sur.R_sd)
        self.ls = ((torch.log10(self.dt) - sur.ldt_mu) / sur.ldt_sd)[:, None]
        self.fref = self._feat(self.Tref.reshape(-1), self.Yref.reshape(-1, self.Yref.shape[-1]))
        self.fref = self.fref.reshape(self.Tref.shape[0], self.n, -1)

    def _feat(self, T, Y):
        torch = self.torch
        bc = ((torch.clamp(Y, min=0.0) + BC_FLOOR) ** BC_LAMBDA - 1.0) / BC_LAMBDA
        return (torch.cat([T[:, None], bc], -1) - self.x_mu) / self.x_sd

    def __call__(self, all_segments=False):
        torch = self.torch
        M = len(self.T0)
        i = torch.arange(M) if all_segments else torch.randint(0, M, (min(self.batch, M),))
        T, Y, dt, ls = self.T0[i], self.Y0[i], self.dt[i], self.ls[i]
        h0 = self.th.nasa.enthalpy(Y, T)
        loss = 0.0
        for n in range(self.n):
            out, _, _ = self.model(self._feat(T, Y), ls)
            R = (out * self.R_sd + self.R_mu) * (T > self.cfg.T_frozen).to(Y.dtype)[:, None]
            Y = self.th.proj(Y, Y + dt[:, None] * R)
            T = self.th.nasa(Y, h0, T)
            loss = loss + ((self._feat(T, Y) - self.fref[i, n]) ** 2).mean()
        return loss / self.n


# ----------------------------------------------------------------------------------------------- fit

class MoESurrogate:
    """Train, export and evaluate the dt-in / dY-out top-2 MoE (CPU)."""

    def __init__(self, cfg: MoEConfig):
        self.cfg = cfg

    # --- normalisation
    def _prep(self, T, Y, dt):
        x = raw_features(T, Y)
        return (x - self.x_mu) / self.x_sd, ((np.log10(dt) - self.ldt_mu) / self.ldt_sd)[:, None]

    def fit(self, T, Y, dt, dY, weight=None, psi=None, log=print, segments=None, thermo=None, long_segments=None):
        """T (N,), Y (N, S), dt (N,), dY (N, S): physics-exploration pairs only.

        segments (optional): dict T0 (M,), Y0 (M, S), dt (M,), Tref (M, n), Yref (M, n, S) = reference ARC22
        trajectories at constant (h, p) sampled every dt (scripts/26 writes segments.npz). With `thermo`
        (RolloutThermo) the joint stage adds the closed-loop rollout loss: the model is stepped n times on its own
        output (element projection + NASA-7 T inversion, as in the C core) and the error is taken in the
        standardised feature space [T, BoxCox(Y)] at every step.
        """
        torch = _torch()
        c = self.cfg
        torch.manual_seed(c.seed), np.random.seed(c.seed)
        torch.set_num_threads(c.threads)
        N, S = Y.shape
        if not c.species:
            c.species = [f"Y{k}" for k in range(S)]
        R = dY / dt[:, None]
        x = raw_features(T, Y)
        self.x_mu, self.x_sd = x.mean(0), np.where(x.std(0) > 0, x.std(0), 1.0)
        ldt = np.log10(dt)
        self.ldt_mu, self.ldt_sd = ldt.mean(), max(ldt.std(), 1e-6)
        self.R_mu, self.R_sd = R.mean(0), np.where(R.std(0) > 0, R.std(0), 1.0)
        xs, ls = self._prep(T, Y, dt)
        Rs = (R - self.R_mu) / self.R_sd
        psi = stiffness_proxy(Y, R) if psi is None else psi
        w = np.ones(N) if weight is None else np.asarray(weight, float)

        self.part = Partition(c).fit(xs, T, psi)
        K = c.n_experts
        s = np.ones((K, S))
        b = np.zeros((K, S))
        for k, idx in enumerate(self.part.buffers):
            mu_k, sd_k = Rs[idx].mean(0), Rs[idx].std(0)
            s[k] = np.where(sd_k > 1e-12, sd_k, 1.0)
            b[k] = mu_k
        model = build_torch_model(xs.shape[1], S, c).double()
        model.s.copy_(torch.as_tensor(s)), model.b.copy_(torch.as_tensor(b))
        tx, tl, tR = (torch.as_tensor(a) for a in (xs, ls, Rs))
        tw = torch.as_tensor(w)
        lab = torch.as_tensor(self.part.labels)
        hist = {}
        self.loss_mask = None
        if c.loss_species:
            mk = np.zeros(S)
            for nm in c.loss_species:
                mk[list(c.species).index(nm)] = 1.0
            self.loss_mask = torch.as_tensor(mk)
            log(f"[moe] losses on species {list(c.loss_species)} only")
        M = self.loss_mask
        sl = _StateLoss(self, Y, dt, dY, c) if c.w_state > 0 else None
        ril = _RelIncLoss(self, T, dt, dY, c, log) if c.w_relinc > 0 else None
        hl = _HrrLoss(self, T, Y, dt, dY, thermo, c) if (c.w_hrr > 0 and thermo is not None) else None
        nl = _NoxLoss(self, T, dt, dY, list(c.species), c) if c.w_nox > 0 else None
        if nl is not None:
            log(f"[moe] one-step NOx loss, weight {c.w_nox}, T > {c.nox_tmin} K ({nl.n_hot} pairs), eps {c.nox_eps}")
        pj = _Projector(self, Y, dt, thermo) if ((c.proj_loss or c.w_elem > 0) and thermo is not None) else None
        if pj is not None:
            log(f"[moe] projected-increment losses: {c.proj_loss}, element penalty weight {c.w_elem}")
        P = (lambda ii, g: pj(ii, g)) if (pj is not None and c.proj_loss) else (lambda ii, g: g)
        if hl is not None:
            log(f"[moe] one-step heat-release loss, weight {c.w_hrr}, eps {c.hrr_eps}, tail {c.hrr_tail}")
        if sl is not None:
            log(f"[moe] one-step loss: {c.w_rate} x rate + {c.w_state} x state (Box-Cox {c.state_mode}, floor {c.state_floor})")

        # stage 1A: router warm start on cluster labels
        opt = torch.optim.AdamW(model.router.parameters(), lr=c.lr_router)
        ce = torch.nn.CrossEntropyLoss(label_smoothing=c.label_smooth)
        for ep in range(c.epochs_router):
            for i in torch.randperm(N).split(c.batch):
                opt.zero_grad()
                loss = ce(model.router(tx[i]), lab[i])
                loss.backward(), opt.step()
        acc = (model.router(tx).argmax(1) == lab).double().mean().item()
        hist["router_acc"] = acc
        log(f"[moe] stage 1A router accuracy {acc:.4f}")

        # stage 1B: each expert on its buffered subset, local normalised rate space
        for k, idx in enumerate(self.part.buffers):
            ex = model.experts[k]
            opt = torch.optim.AdamW(ex.parameters(), lr=c.lr_expert)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, max(c.epochs_expert, 1))
            ii = torch.as_tensor(idx)
            tgt = (tR[ii] - model.b[k]) / model.s[k]
            for ep in range(c.epochs_expert):
                for j in torch.randperm(len(ii)).split(c.batch):
                    opt.zero_grad()
                    e = ex(torch.cat([tx[ii[j]], tl[ii[j]]], -1))
                    g_raw = model.s[k] * e + model.b[k]
                    g = P(ii[j], g_raw)
                    loss = c.w_rate * _cmean(((g - model.b[k]) / model.s[k] - tgt[j]) ** 2 * tw[ii[j], None], M)
                    if sl is not None:
                        loss = loss + c.w_state * sl(ii[j], g)
                    if hl is not None:
                        loss = loss + c.w_hrr * hl(ii[j], g)
                    if nl is not None:
                        loss = loss + c.w_nox * nl(ii[j], g)
                    if ril is not None:
                        loss = loss + c.w_relinc * ril(ii[j], g)
                    if pj is not None and c.w_elem > 0:
                        loss = loss + c.w_elem * pj.elem(ii[j], g_raw)
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ex.parameters(), 2.0)
                    opt.step()
                sched.step()
            log(f"[moe] stage 1B expert {k}: n={len(idx)} local MSE {loss.item():.4g}")

        # stage 2: joint fine tuning
        opt = torch.optim.AdamW([{"params": model.router.parameters(), "lr": c.lr_joint_router},
                                 {"params": model.experts.parameters(), "lr": c.lr_joint_expert}])
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, max(c.epochs_joint, 1))
        inv_s = torch.clamp(1.0 / model.s, max=c.local_weight_cap)
        roll = None
        if segments is not None and thermo is not None and c.w_rollout > 0 and len(segments["T0"]):
            roll = _RolloutLoss(model, segments, thermo, self, c)
            log(f"[moe] rollout loss on {len(segments['T0'])} segments x {roll.n} steps, weight {c.w_rollout}, "
                f"from joint epoch {int(c.rollout_start * c.epochs_joint) + 1}")
        lroll = lval = None
        if long_segments is not None and thermo is not None and c.w_long > 0 and len(long_segments["T0"]):
            M = len(long_segments["T0"])
            perm = np.random.default_rng(c.seed + 99).permutation(M)
            nv = int(c.long_val * M) if c.long_val > 0 else 0
            pick = lambda ii: {k: np.asarray(long_segments[k])[ii] for k in ("T0", "Y0", "dt", "Tref", "Yref")}
            lval = _RolloutLoss(model, pick(perm[:nv]), thermo, self, c) if nv else None
            long_segments = pick(perm[nv:])
            lroll = _RolloutLoss(model, long_segments, thermo, self, c, batch=c.long_batch)
            best = (np.inf, None, -1)
            log(f"[moe] long rollout loss on {len(long_segments['T0'])} segments x {lroll.n} steps, weight {c.w_long},"
                f" every {c.long_every} batches")
        l_roll = torch.zeros(())
        l_long = torch.zeros(())
        nb = 0
        for ep in range(c.epochs_joint):
            use_roll = roll is not None and ep >= int(c.rollout_start * c.epochs_joint)
            for i in torch.randperm(N).split(c.batch):
                nb += 1
                opt.zero_grad()
                out_raw, z, (w1, w2, k1, k2) = model(tx[i], tl[i])
                out = P(i, out_raw)
                err = out - tR[i]
                l_glob = _cmean(err ** 2 * tw[i, None], M)
                l_state = sl(i, out) if sl is not None else torch.zeros(())
                l_hrr = hl(i, out) if hl is not None else torch.zeros(())
                l_nox = nl(i, out) if nl is not None else torch.zeros(())
                l_ri = ril(i, out) if ril is not None else torch.zeros(())
                l_elem = pj.elem(i, out_raw) if (pj is not None and c.w_elem > 0) else torch.zeros(())
                l_loc = _cmean((err * (w1[:, None] * inv_s[k1] + w2[:, None] * inv_s[k2])) ** 2, M)
                l_ce = ce(z, lab[i])
                p = torch.softmax(z, -1).mean(0)
                frac = torch.zeros(K, dtype=z.dtype).index_add_(0, k1, w1).index_add_(0, k2, w2) / len(i)
                l_bal = K * (p * frac).sum()
                loss = (c.w_rate * l_glob + c.w_state * l_state + c.w_hrr * l_hrr + c.w_nox * l_nox + c.w_relinc * l_ri + c.w_elem * l_elem + c.w_local * l_loc + c.w_anchor * l_ce
                        + c.w_balance * l_bal)
                if use_roll and nb % c.rollout_every == 0:
                    l_roll = roll()
                    loss = loss + c.w_rollout * l_roll
                if lroll is not None and ep >= int(c.rollout_start * c.epochs_joint) and nb % c.long_every == 0:
                    l_long = lroll()
                    if torch.isfinite(l_long):
                        loss = loss + c.w_long * l_long
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()
            sched.step()
            if lval is not None and ep >= int(c.rollout_start * c.epochs_joint):
                with torch.no_grad():
                    v = lval(all_segments=True).item()
                if np.isfinite(v) and v < best[0]:
                    best = (v, copy.deepcopy(model.state_dict()), ep + 1)
                log(f"[moe] epoch {ep + 1} held-out long rollout {v:.4g} (best {best[0]:.4g} @ {best[2]})")
            if ep % max(1, c.epochs_joint // 10) == 0 or ep == c.epochs_joint - 1:
                log(f"[moe] stage 2 epoch {ep + 1}/{c.epochs_joint} glob {l_glob.item():.4g} loc {l_loc.item():.4g}"
                    f" state {l_state.item():.4g} hrr {l_hrr.item():.4g} nox {l_nox.item():.4g} relinc {l_ri.item():.4g} elem {l_elem.item():.4g} roll {l_roll.item():.4g} long {l_long.item():.4g}")
        if lval is not None and best[1] is not None:
            model.load_state_dict(best[1])
            hist["best_epoch"], hist["best_long_val"] = best[2], best[0]
            log(f"[moe] kept joint epoch {best[2]} (held-out long rollout {best[0]:.4g})")
        hist["final_glob_mse"] = l_glob.item()
        if roll is not None:
            with torch.no_grad():
                hist["final_rollout"] = roll(all_segments=True).item()
            log(f"[moe] final rollout loss (all segments) {hist['final_rollout']:.4g}")
        if lroll is not None:
            with torch.no_grad():
                hist["final_long"] = lroll(all_segments=True).item()
            log(f"[moe] final long rollout loss (all segments) {hist['final_long']:.4g}")
        self.torch_model, self.history = model, hist
        self.export_arrays()
        return self

    # --- export
    def export_arrays(self):
        """Fold the global de-standardisation and per-expert scaling into each expert's last layer.

        Exported expert k returns the PHYSICAL rate R (1/s) directly: R = W_k h + d_k.
        """
        m, c = self.torch_model, self.cfg
        arr = {"x_mu": self.x_mu, "x_sd": self.x_sd, "ldt": np.array([self.ldt_mu, self.ldt_sd]),
               "centroids": self.part.centroids, "pca_mean": self.part.pca_mean, "pca_U": self.part.pca_U,
               "tau_pca": self.part.tau_pca,
               "cfg": np.array([c.tau_gate, c.disc_limit, c.pos_limit, c.dt_min, c.dt_max, c.T_frozen])}
        r = [l for l in m.router if hasattr(l, "weight")]
        arr["r_W0"], arr["r_b0"] = r[0].weight.detach().numpy(), r[0].bias.detach().numpy()
        arr["r_W1"], arr["r_b1"] = r[1].weight.detach().numpy(), r[1].bias.detach().numpy()
        for k, ex in enumerate(m.experts):
            lin = [l for l in ex if hasattr(l, "weight")]
            for j, l in enumerate(lin[:-1]):
                arr[f"e{k}_W{j}"], arr[f"e{k}_b{j}"] = l.weight.detach().numpy(), l.bias.detach().numpy()
            W, d = lin[-1].weight.detach().numpy(), lin[-1].bias.detach().numpy()
            s, b = m.s[k].numpy(), m.b[k].numpy()
            # R = R_sd * (s * (W h + d) + b) + R_mu
            g = self.R_sd * s
            arr[f"e{k}_W{len(lin) - 1}"] = W * g[:, None]
            arr[f"e{k}_b{len(lin) - 1}"] = g * d + self.R_sd * b + self.R_mu
        arr["n_layers"] = np.array([len(lin)])
        self.arrays = arr
        return arr

    def save(self, path_npz):
        np.savez(path_npz, **self.arrays)
        meta = {"format": "covloop-moe-v3", "species": self.cfg.species, "config": asdict(self.cfg),
                "history": getattr(self, "history", {})}
        with open(str(path_npz).replace(".npz", ".json"), "w") as f:
            json.dump(meta, f, indent=1)

    def torch_rate(self, T, Y, dt):
        """Physical rate from the torch model (for parity tests)."""
        torch = _torch()
        xs, ls = self._prep(T, Y, dt)
        with torch.no_grad():
            out, _, _ = self.torch_model(torch.as_tensor(xs), torch.as_tensor(ls))
        return out.numpy() * self.R_sd + self.R_mu


# ----------------------------------------------------------------------------------------------- numpy inference

def _silu(a):
    return a / (1.0 + np.exp(-a))


class CPUFastMoE:
    """Dependency-free numpy/BLAS inference of an exported model (same maths as the planned C++ loader)."""

    def __init__(self, arrays):
        self.a = dict(arrays)
        self.nl = int(self.a["n_layers"][0])
        self.K = self.a["centroids"].shape[0]
        self.tau, self.disc_limit, self.pos_limit, self.dt_min, self.dt_max, self.T_frozen = self.a["cfg"]

    @classmethod
    def load(cls, path_npz):
        return cls(np.load(path_npz))

    def features(self, T, Y, dt):
        xs = (raw_features(T, Y) - self.a["x_mu"]) / self.a["x_sd"]
        mu, sd = self.a["ldt"]
        return xs, ((np.log10(dt) - mu) / sd)[:, None]

    def _expert(self, k, xs, ls):
        h = np.concatenate([xs, ls], 1)
        for j in range(self.nl):
            h = h @ self.a[f"e{k}_W{j}"].T + self.a[f"e{k}_b{j}"]
            if j < self.nl - 1:
                h = _silu(h)
        return h

    def rate(self, T, Y, dt):
        """Physical rate R (N, S), gate info, and the trust flags of the tri-modal gate."""
        xs, ls = self.features(T, Y, dt)
        z = _silu(xs @ self.a["r_W0"].T + self.a["r_b0"]) @ self.a["r_W1"].T + self.a["r_b1"]
        idx = np.argsort(-z, 1)[:, :2]
        k1, k2 = idx[:, 0], idx[:, 1]
        zz = np.take_along_axis(z, idx, 1)
        u = np.clip((zz[:, 0] - zz[:, 1]) / self.tau, 0.0, 1.0)
        w2 = 0.25 * (1.0 - u) ** 2 * (2.0 + u)
        w1 = 1.0 - w2
        R = np.zeros((len(xs), self.a[f"e0_b{self.nl - 1}"].shape[0]))
        R2 = np.zeros_like(R)
        for k in range(self.K):
            i = k1 == k
            if i.any():
                R[i] += w1[i, None] * (e := self._expert(k, xs[i], ls[i]))
            j = (k2 == k) & (w2 > 0)
            if j.any():
                e2 = self._expert(k, xs[j], ls[j])
                R[j] += w2[j, None] * e2
                R2[j] = e2
        # trust gate (1): local PCA residual
        r1 = self._pca_ratio(xs, k1)
        boundary = w2 > 0
        pca_ood = r1 > 1.0
        gate_ratio = r1.copy()
        if boundary.any():
            r2 = self._pca_ratio(xs[boundary], k2[boundary])
            gate_ratio[boundary] = np.minimum(r1[boundary], r2)
            pca_ood = gate_ratio > 1.0
        info = {"k1": k1, "k2": k2, "w1": w1, "w2": w2, "pca_ratio": r1, "gate_ratio": gate_ratio, "pca_ood": pca_ood,
                "boundary": boundary}
        # (2) inter-expert discrepancy, needs expert-1 output on boundary cells
        disc = np.zeros(len(xs))
        if boundary.any():
            b = np.where(boundary)[0]
            e1 = np.stack([self._expert(k1[i], xs[i:i + 1], ls[i:i + 1])[0] for i in b])
            disc[b] = np.abs((e1 - R2[b]) * dt[b, None]).sum(1)
        info["disc"] = disc
        return R, info

    def _pca_ratio(self, xs, k):
        out = np.empty(len(xs))
        for kk in np.unique(k):
            i = k == kk
            v = xs[i] - self.a["pca_mean"][kk]
            U = self.a["pca_U"][kk]
            out[i] = np.linalg.norm(v - (v @ U.T) @ U, axis=1) / self.a["tau_pca"][kk]
        return out

    def step(self, T, Y, dt, A=None):
        """One chemistry step: Y_new (projected if element matrix A given) and the trust mask (True = DI fallback)."""
        T, Y, dt = np.asarray(T, float), np.asarray(Y, float), np.asarray(dt, float)
        Y_new, fallback = Y.copy(), np.zeros(len(T), bool)
        act = T >= self.T_frozen
        out_dt = (dt < self.dt_min * (1 - 1e-9)) | (dt > self.dt_max * (1 + 1e-9))
        if act.any():
            R, info = self.rate(T[act], Y[act], dt[act])
            Yc = Y[act] + dt[act, None] * R
            fb = info["pca_ood"] | (info["disc"] > self.disc_limit) | (Yc.min(1) < self.pos_limit) | out_dt[act]
            if A is not None:
                Yc = project_elements(Y[act], Yc, A)
            Y_new[act] = Yc
            fallback[act] = fb
        return Y_new, fallback


def project_elements(Y0, Yc, A, n_iter=3, w_eps=1e-15):
    """Abundance-weighted active-set projection onto {Y >= 0, A Y = A Y0} (numpy twin of physics.NullSpaceProjection)."""
    Y = np.maximum(Yc, 0.0)
    for _ in range(n_iter):
        Y = np.maximum(Y, 0.0)
        r = (Y - Y0) @ A.T
        w = Y + w_eps
        G = np.einsum("mk,bk,nk->bmn", A, w, A) + 1e-18 * np.eye(A.shape[0])
        lam = np.linalg.solve(G, r[..., None])[..., 0]
        Y = Y - w * (lam @ A)
    return np.maximum(Y, 0.0)


# ----------------------------------------------------------------------------------------------- C core export

def write_core_model(path, arrays, species, mech="gri30.yaml", P_ref=101325.0, lam=BC_LAMBDA):
    """Write an exported MoE (MoESurrogate.arrays) as a CHEMMANIFOLD_SURROGATE v1 file, arch "moe_top2", read by
    fluent/udf/chemmanifold_core.c (Fluent UDF and OpenFOAM userChemStep). Thermo (NASA-7) and the element
    matrix come from `mech` restricted to `species` (for ARC22: gri30.yaml and the 22 transported species)."""
    import cantera as ct
    full = ct.Solution(mech)
    gas = ct.Solution(thermo="ideal-gas", species=[full.species(s) for s in species])
    Ns, Ne = gas.n_species, gas.n_elements
    A = np.array([[gas.n_atoms(k, m) * gas.atomic_weights[m] / gas.molecular_weights[k] for k in range(Ns)]
                  for m in range(Ne)])
    T_mid = np.array([sp.thermo.coeffs[0] for sp in gas.species()])
    a_hi = np.array([sp.thermo.coeffs[1:8] for sp in gas.species()])
    a_lo = np.array([sp.thermo.coeffs[8:15] for sp in gas.species()])
    a = arrays
    tau, disc, pos, dt_min, dt_max, T_frozen = a["cfg"]
    K, nl = a["centroids"].shape[0], int(a["n_layers"][0])
    lines = ["CHEMMANIFOLD_SURROGATE 1", "S arch 1 moe_top2", f"S species {Ns} " + " ".join(species),
             f"S elements {Ne} " + " ".join(gas.element_names)]

    def arr(name, v):
        v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
        lines.append(f"A {name} {v.size} " + " ".join("%.17g" % x for x in v))

    arr("n_species", Ns); arr("n_elements", Ne); arr("boxcox_lambda", lam)
    arr("dt_base", np.sqrt(dt_min * dt_max)); arr("dt_min", dt_min); arr("dt_max", dt_max); arr("P_ref", P_ref)
    arr("mu_y", np.zeros(Ns)); arr("sigma_y", np.ones(Ns))           # unused by the MoE (own features)
    arr("ctx_mu", [1000.0, P_ref, 0.0, -4.0]); arr("ctx_sigma", [1.0, 1e-12, 1.0, 1.0])
    for k, v in (("A", A), ("W", gas.molecular_weights), ("T_mid", T_mid), ("a_lo", a_lo), ("a_hi", a_hi)):
        arr(k, v)
    arr("moe.K", K); arr("moe.n_layers", nl); arr("moe.n_pca", a["pca_U"].shape[1])
    arr("moe.hidden", a["e0_b0"].size); arr("moe.tau_gate", tau); arr("moe.disc_limit", disc)
    arr("moe.pos_limit", pos); arr("moe.bc_floor", BC_FLOOR); arr("moe.T_frozen", T_frozen)
    arr("moe.ldt_mu", a["ldt"][0]); arr("moe.ldt_sd", a["ldt"][1])
    arr("moe.x_mu", a["x_mu"]); arr("moe.x_sd", a["x_sd"])
    arr("moe.pca_mean", a["pca_mean"]); arr("moe.pca_U", a["pca_U"]); arr("moe.tau_pca", a["tau_pca"])
    arr("moe.r0.weight", a["r_W0"]); arr("moe.r0.bias", a["r_b0"])
    arr("moe.r1.weight", a["r_W1"]); arr("moe.r1.bias", a["r_b1"])
    for k in range(K):
        for j in range(nl):
            arr(f"moe.e{k}.{j}.weight", a[f"e{k}_W{j}"]); arr(f"moe.e{k}.{j}.bias", a[f"e{k}_b{j}"])
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return A


def nox_override(members, A, species, Y0, T0, dt, Yb, Tb=None, T_freeze=450.0, max_sub=50):
    """numpy twin of cme_nox_apply (fluent/udf/chemmanifold_ensemble.c, E6): the mean rate of the NOx `members`
    (CPUFastMoE) replaces the increments of every N-containing species except N2 in the base output Yb; N2 closes
    the N balance of Y0 and the non-N species are rescaled to sum Y = 1. Sub-steps as cm_advance; in sub-step s the
    non-N species and T are interpolated between the input and the base output (Tb = T0 if not given).
    Cells below T_freeze keep Yb. Returns the new Y (N, S)."""
    Y0, Yb = np.asarray(Y0, float), np.asarray(Yb, float)
    T0, dt = np.asarray(T0, float), np.asarray(dt, float)
    Tb = T0 if Tb is None else np.asarray(Tb, float)
    kN2 = species.index("N2")
    rowN = int(np.argmax(A[:, kN2]))
    ovr = (A[rowN] > 0) & (np.arange(len(species)) != kN2)
    dt_min, dt_max = members[0].dt_min, members[0].dt_max
    act = (dt > 0) & (T0 >= T_freeze)
    small = dt < dt_min
    n = np.where(small, 1, np.maximum(1, np.ceil(dt / dt_max * (1 - 1e-12)))).astype(int)
    dts = np.where(small, dt_min, np.where(n > max_sub, dt_max, dt / n))
    n = np.minimum(n, max_sub)
    scale = np.where(small, dt / dt_min, 1.0)
    Yn = Y0.copy()
    for s in range(int(n[act].max()) if act.any() else 0):
        i = np.where(act & (n > s))[0]
        f = (s / n[i])[:, None]
        X = np.where(ovr, Yn[i], Y0[i] + f * (Yb[i] - Y0[i]))
        Ts = T0[i] + f[:, 0] * (Tb[i] - T0[i])
        R = np.mean([m.rate(Ts, X, dts[i])[0] for m in members], 0)
        Yn[np.ix_(i, ovr)] = np.maximum(Yn[np.ix_(i, ovr)] + (scale[i] * dts[i])[:, None] * R[:, ovr], 0.0)
    Y = Yb.copy()
    i = np.where(act)[0]
    Y[np.ix_(i, ovr)] = Yn[np.ix_(i, ovr)]
    Y[i, kN2] = np.maximum(0.0, (Y0[i] @ A[rowN] - Y[np.ix_(i, ovr)] @ A[rowN, ovr]) / A[rowN, kN2])
    nz = ovr.copy(); nz[kN2] = True
    sN, sO = Y[np.ix_(i, nz)].sum(1), Y[np.ix_(i, ~nz)].sum(1)
    Y[np.ix_(i, ~nz)] *= ((1.0 - sN) / sO)[:, None]
    return Y
