#!/usr/bin/env python3
"""ANN benchmark scorer: the same L0 one-step metrics (and optionally L1 = G0 0D ignition) for every model.

  python scripts/52_annbench_score.py HELDOUT.npz --models DIR [DIR ...] [--ens NAME=DIR,DIR,...] [--g0] --out scores.csv
Models: annbench (bench.pt), COVLOOP MoE (moe.npz) or the GBT floor (gbt.pkl). An ensemble averages member rates
(= plug-in "blend mean" before the element projection).
L0 metrics on the held-out pairs (never seen in training):
  nrmse_all / nrmse_rad / nrmse_maj  increment error ||dY_pred - dY|| / ||dY|| per species, mean over the group
  dT_hot_K, dT_hot_p95_K             |T(t+dt)| error after projection + NASA-7 T inversion, pairs with T > 1000 K
  hrr_med_rel                        median |HRR_pred - HRR| / |HRR| over pairs with |HRR| > 1 % of max
  hrr_ratio_<band>                   sum HRR_pred / sum HRR per T band (1200-2000 K, s_k bands)
  sk_bias                            sum_k s_k (ratio_k - 1): first-order S_L bias predicted by the ARC22 sensitivities
  elem_raw                           mean relative element imbalance of the raw increment
  us_per_state                       inference time, 1 thread, batches of 4096
L1 (--g0): scripts/30 cases phi 0.7/1.0/1.4 x T0 1100/1300/1500 K, dt 1e-5, 30 ms; mean |tau err| (%) of igniting
cases, spurious ignitions at 1100 K. Diagnostic only (decision 2026-12-03).
"""
import argparse, csv, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import torch
from chemmanifold import annbench as ab
from chemmanifold.moe import RolloutThermo, project_elements
from chemmanifold.general_sampling import SKEL

BANDS = [(1200, 1400, 0.029), (1400, 1600, 0.10), (1600, 1800, 0.29), (1800, 2000, 0.085)]
RAD, MAJ = ["H", "O", "OH", "HO2"], ["CH4", "O2", "CO", "CO2", "H2O"]


class Ensemble:
    def __init__(self, members):
        self.m = members
        self.T_frozen = min(getattr(x, "T_frozen", None) or x.cfg.T_frozen for x in members)

    def rate(self, T, Y, dt):
        return np.mean([x.rate(T, Y, dt) for x in self.m], 0)

    def step(self, T, Y, dt, A=None):
        Yn = Y.copy()
        act = T >= self.T_frozen
        if act.any():
            Yc = Y[act] + dt[act, None] * self.rate(T[act], Y[act], dt[act])
            Yn[act] = project_elements(Y[act], Yc, A) if A is not None else Yc
        return Yn, np.zeros(len(T), bool)


def l0(model, H, th, sp, timing=True):
    T, Y, dt, dY = H["T"], H["Y"], H["dt"], H["dY"]
    act = T >= 450.0
    R = np.zeros_like(Y)
    R[act] = model.rate(T[act], Y[act], dt[act])
    dYp = dt[:, None] * R
    e = np.sqrt(((dYp - dY) ** 2).mean(0)) / np.maximum(np.sqrt((dY ** 2).mean(0)), 1e-300)
    out = {"nrmse_all": float(e.mean()), "nrmse_rad": float(np.mean([e[sp.index(s)] for s in RAD])),
           "nrmse_maj": float(np.mean([e[sp.index(s)] for s in MAJ]))}
    for s in ("NO", "CH3", "CH2O"):
        if s in sp:
            out[f"nrmse_{s}"] = float(e[sp.index(s)])
    A = th.proj.A.numpy()
    hot = T > 1000.0
    tT, tY = torch.as_tensor(T[hot]), torch.as_tensor(Y[hot])
    h0 = th.nasa.enthalpy(tY, tT)
    Yp = project_elements(Y[hot], Y[hot] + dYp[hot], A)
    Tp = th.nasa(torch.as_tensor(Yp), h0, tT).numpy()
    Tr = th.nasa(torch.as_tensor(Y[hot] + dY[hot]), h0, tT).numpy()
    dT = np.abs(Tp - Tr)
    out["dT_hot_K"], out["dT_hot_p95_K"] = float(dT.mean()), float(np.quantile(dT, 0.95))
    _, h = th.nasa.species_cp_h(torch.as_tensor(T))
    h = h.numpy()
    q = -(h * R).sum(1)
    qr = -(h * dY / dt[:, None]).sum(1)
    big = np.abs(qr) > 0.01 * np.abs(qr).max()
    out["hrr_med_rel"] = float(np.median(np.abs(q[big] - qr[big]) / np.abs(qr[big])))
    skb = 0.0
    for lo, hi, s in BANDS:
        b = (T >= lo) & (T < hi)
        r = q[b].sum() / qr[b].sum() if b.any() and qr[b].sum() != 0 else np.nan
        out[f"hrr_ratio_{lo}_{hi}"] = float(r)
        skb += s * (r - 1.0)
    out["sk_bias"] = float(skb)
    num = np.linalg.norm(dYp @ A.T, axis=1)
    den = np.linalg.norm(np.abs(dYp) @ np.abs(A).T, axis=1) + 1e-300
    out["elem_raw"] = float((num / den)[act].mean())
    if timing:
        torch.set_num_threads(1)
        n = min(4096, len(T))
        i = np.where(act)[0][:n]
        model.rate(T[i], Y[i], dt[i])
        t0 = time.perf_counter()
        for _ in range(3):
            model.rate(T[i], Y[i], dt[i])
        out["us_per_state"] = float((time.perf_counter() - t0) / (3 * len(i)) * 1e6)
    return out


G0_REF = {}


def g0(model, th, sp, dt=1e-5, t_end=0.03):
    from chemmanifold import general_sampling as gs
    import cantera as ct
    from scipy.integrate import solve_ivp
    arc = gs.ARC()
    gas = ct.Solution(gs.SKEL)
    idx = [gas.species_index(s) for s in arc.ode]
    assert list(arc.ode) == list(sp)
    n = int(round(t_end / dt)); t = dt * np.arange(1, n + 1)
    A = th.proj.A.numpy()
    errs, spurious, fails = [], 0, 0
    for p in (0.7, 1.0, 1.4):
        for T0 in (1100.0, 1300.0, 1500.0):
            gas.set_equivalence_ratio(p, "CH4", gs.AIR); gas.TP = T0, gs.P0
            Y0 = gas.Y[idx]; Y0 = Y0 / Y0.sum()
            if (p, T0) not in G0_REF:
                sol = solve_ivp(lambda _, y: arc.rhs(y), (0.0, t[-1]), np.append(Y0, T0), method="BDF", t_eval=t,
                                rtol=1e-8, atol=1e-14)
                G0_REF[(p, T0)] = sol.y[22]
            Tref = G0_REF[(p, T0)]
            Y, T = Y0[None].copy(), np.array([T0])
            h0 = th.nasa.enthalpy(torch.as_tensor(Y), torch.as_tensor(T))
            Ts = []
            for _ in range(n):
                Y, _ = model.step(T, Y, np.array([dt]), A=A)
                T = th.nasa(torch.as_tensor(Y), h0, torch.as_tensor(T)).numpy()
                Ts.append(T[0])
                if not np.isfinite(T[0]):
                    break
            Ts = np.array(Ts + [np.nan] * (n - len(Ts)))
            ir, im = np.where(Tref > T0 + 400)[0], np.where(Ts > T0 + 400)[0]
            if len(ir):
                if len(im):
                    errs.append(abs(t[im[0]] - t[ir[0]]) / t[ir[0]] * 100)
                else:
                    fails += 1
            elif len(im):
                spurious += 1
    return {"g0_tau_err_pct": float(np.mean(errs)) if errs else np.nan, "g0_no_ignition": fails,
            "g0_spurious": spurious}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("heldout")
    ap.add_argument("--models", nargs="*", default=[])
    ap.add_argument("--ens", nargs="*", default=[], help="NAME=DIR,DIR,...")
    ap.add_argument("--g0", action="store_true")
    ap.add_argument("--max", type=int, default=0, help="score on the first N held-out pairs only (smoke)")
    ap.add_argument("--mech", default=SKEL)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    H = dict(np.load(a.heldout, allow_pickle=True))
    sp = [str(s) for s in H["species"]]
    if a.max:
        H = {k: (v[:a.max] if k != "species" else v) for k, v in H.items()}
    th = RolloutThermo(sp, a.mech)
    jobs = [(os.path.basename(d.rstrip("/")), d, [d]) for d in a.models]
    for e in a.ens:
        name, dirs = e.split("=", 1)
        jobs.append((name, ",".join(dirs.split(",")), dirs.split(",")))
    rows = []
    for name, src, dirs in jobs:
        ms = [ab.load_any(d) for d in dirs]
        model = ms[0] if len(ms) == 1 else Ensemble(ms)
        r = {"model": name, "members": len(ms), "source": src}
        try:
            r["n_params"] = getattr(ms[0], "n_params", lambda: None)() if callable(getattr(ms[0], "n_params", None)) \
                else getattr(ms[0], "n_params", "")
        except Exception:
            r["n_params"] = ""
        t0 = time.time()
        r.update(l0(model, H, th, sp))
        if a.g0:
            r.update(g0(model, th, sp))
        r["score_s"] = round(time.time() - t0, 1)
        rows.append(r)
        print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()), flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
