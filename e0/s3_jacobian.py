#!/usr/bin/env python3
"""E0 step 3: spectra of the one-step map Jacobians (surrogate vs ARC22) on cells of each model's own coupled fields.

Cells: about --n (2000) per model and time, stratified by the T bands of step 2 (equal count per band where the band
has cells; within a band drawn with probability proportional to cell mass, without replacement); each cell carries the
weight w = band mass / band sample size, so weighted sums estimate mass fractions.
State: the 22 mass fractions Y at fixed enthalpy h and pressure p (T follows from h); the one-step map is Y -> Y' over
the save's flow step dt.
  surrogate: J = dY'/dY of the plug-in step (userChemStep C core via e0/libe0.so; T re-solved from h for each
             perturbed Y; central differences, step max(1e-6 Y_j, 1e-14), forward where Y_j is below the step);
             all models are exported to the C core, so the same code serves single models and ensembles;
  ARC22:     CVODES forward sensitivities of (Y, T)(dt) to (Y, T)(0) (BDF, rtol 1e-6, atol 1e-12; spectral radii
             agree with rtol 1e-8 to 6 digits on test cells), chained with
             dT0/dY_k = -h_k / cp at fixed h.
Conserved directions: element masses (A Y' = A Y, rows C H O N) are removed by compressing J onto null(A)
(orthonormal basis Q, 18 dims): J_r = Q^T J Q; enthalpy is not a state variable here (h fixed). Spectral radius
rho = max |eig(J_r)|. Spurious growth: rho_model > 1.001 where rho_ARC22 < 1.001.
The species with the largest component of the leading eigenvector is kept per cell (sp_m, sp_a) and the top 3 among
spurious cells in the summary (spurious_mode_species).
Also per cell: one-step error of the surrogate vs ARC22 (relative HRR error and scaled state error
||(BC(Y'_model) - BC(Y'_arc)) / x_sd||_2 in the network's Box-Cox species features), for step 4.
  python e0/s3_jacobian.py [--n 2000] [--np 2] [--only REGEX]
"""
import argparse, os, re, sys, time, zlib
from multiprocessing import get_context
import numpy as np
import pandas as pd
from scipy.linalg import null_space

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core
from legs import SP
from fieldsets import BANDS, BAND_NAMES, HF, A22, band_of, bilger, load_state, own_sets, mesh

OUT = "/home/ubuntu/runs/e0"
Q = null_space(A22)                       # 22 x 18
THR = 1.001
_G = {}


def bc(Y, lam=0.1, eps=1e-10):
    return ((np.maximum(Y, 0.0) + eps) ** lam - 1.0) / lam


def sample(T, mass, n, rng):
    b = band_of(T)
    present = [k for k in range(len(BAND_NAMES)) if (b == k).any()]
    per = max(1, n // max(1, len(present)))
    idx, w = [], []
    for k in present:
        c = np.where(b == k)[0]
        m = min(per, len(c))
        pr = mass[c] / mass[c].sum()
        s = rng.choice(c, m, replace=False, p=pr) if m < len(c) else c
        idx.append(s)
        w.append(np.full(m, mass[c].sum() / m))
    return np.concatenate(idx), np.concatenate(w)


def _work(i):
    s, sur = _G["s"], _G["sur"]
    T, p, dt, Y = s["T"][i], s["p"][i], s["dt"], s["Y"][i]
    out = {"i": i, "rho_m": np.nan, "rho_a": np.nan, "lam_m": np.nan + 0j, "lam_a": np.nan + 0j, "fail_m": 0,
           "fail_a": 0, "Ym": None, "Ya": None, "n_m": 0, "n_a": 0, "sp_m": -1, "sp_a": -1}
    try:
        J = sur.jac(T, p, dt, Y, rel=1e-6, dabs=1e-14)
    except Exception:
        J = None
    if J is None or not np.all(np.isfinite(J)):
        out["fail_m"] = 1
    else:
        e, v = np.linalg.eig(Q.T @ J @ Q)
        k = np.argmax(abs(e))
        out.update(rho_m=abs(e[k]), lam_m=e[k], n_m=int((abs(e) > THR).sum()), sp_m=int(np.argmax(abs(Q @ v[:, k]))))
    try:
        rc, Ja, Ya, Ta = core.arc_jacY(p, dt, Y, T, rtol=1e-6, atol=1e-12)
    except Exception:
        rc, Ja = -99, None
    if rc != 0 or Ja is None or not np.all(np.isfinite(Ja)):
        out["fail_a"] = 1
    else:
        e, v = np.linalg.eig(Q.T @ Ja @ Q)
        k = np.argmax(abs(e))
        out.update(rho_a=abs(e[k]), lam_a=e[k], n_a=int((abs(e) > THR).sum()), Ya=Ya,
                   sp_a=int(np.argmax(abs(Q @ v[:, k]))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--np", type=int, default=2)
    ap.add_argument("--only")
    a = ap.parse_args()
    os.makedirs(f"{OUT}/cells", exist_ok=True)
    meshes = {c: mesh(c) for c in ("A", "B")}
    out_csv = f"{OUT}/jacobian_summary.csv"
    done = pd.read_csv(out_csv) if os.path.exists(out_csv) else pd.DataFrame()
    have = set(zip(done.get("model", []), done.get("case", []), done.get("time", [])))
    rows = done.to_dict("records")
    for model, mf, case, leg, d, t, rel in own_sets():
        if (a.only and not re.search(a.only, model)) or (model, case, float(t)) in have:
            continue
        t0 = time.time()
        x, y, V = meshes[case]
        s = load_state(d, t)
        mass = s["rho"] * V
        rng = np.random.default_rng(zlib.crc32(f"{model}|{case}|{t}".encode()))
        idx, w = sample(s["T"], mass, a.n, rng)
        sur = core.Surrogate(mf)
        _G.update(s=s, sur=sur)
        with get_context("fork").Pool(a.np) as pool:
            res = pool.map(_work, list(idx), chunksize=8)
        # one-step outputs of the surrogate on the sampled cells (batched) for the error columns
        Ym, Tm, rcm, _ = sur.advance(s["T"][idx], s["p"][idx], s["dt"], s["Y"][idx])
        rho_m = np.array([r["rho_m"] for r in res]); rho_a = np.array([r["rho_a"] for r in res])
        lam_m = np.array([r["lam_m"] for r in res]); lam_a = np.array([r["lam_a"] for r in res])
        n_m = np.array([r["n_m"] for r in res]); n_a = np.array([r["n_a"] for r in res])
        sp_m = np.array([r["sp_m"] for r in res]); sp_a = np.array([r["sp_a"] for r in res])
        fm = np.array([r["fail_m"] for r in res], bool); fa = np.array([r["fail_a"] for r in res], bool)
        Ya = np.array([r["Ya"] if r["Ya"] is not None else np.full(22, np.nan) for r in res])
        Y0 = s["Y"][idx]
        w_ = (s["rho"][idx] / s["dt"])
        Qm_ = -((Ym - Y0) * HF).sum(1) * w_           # W/m3
        Qa_ = -((Ya - Y0) * HF).sum(1) * w_
        arr = np.load(mf.replace("chemmanifold_model.txt", "moe.npz")) if os.path.exists(
            mf.replace("chemmanifold_model.txt", "moe.npz")) else None
        if arr is None:   # ensemble: member 0 scaler
            first = [l.split()[1] for l in open(mf) if l.startswith("member ")][0]
            arr = np.load(first.replace("chemmanifold_model.txt", "moe.npz"))
        sd = arr["x_sd"][1:]
        err_state = np.linalg.norm((bc(Ym) - bc(Ya)) / sd, axis=1)
        qscale = np.abs(Qa_)
        err_hrr = np.abs(Qm_ - Qa_) / (qscale + 1e-3 * np.nanmax(qscale))
        Tc = s["T"][idx]; bnd = band_of(Tc)
        np.savez_compressed(f"{OUT}/cells/s3_{model.replace('/', '__')}_{case}_{t}.npz", idx=idx.astype(np.int32),
                            w=w, T=Tc, Z=bilger(Y0), band=bnd, x=x[idx], y=y[idx], rho_m=rho_m, rho_a=rho_a,
                            lam_m=lam_m, lam_a=lam_a, n_m=n_m, n_a=n_a, sp_m=sp_m, sp_a=sp_a, fail_m=fm, fail_a=fa, Y0=Y0.astype(np.float32),
                            dt=np.full(len(idx), s["dt"]), Qm=Qm_, Qa=Qa_, err_hrr=err_hrr, err_state=err_state,
                            leg=leg)
        ok = ~fm & ~fa
        sp = ok & (rho_m > THR) & (rho_a < THR)
        base = {"model": model, "case": case, "leg": leg, "time": float(t), "t_rel_ms": rel, "dt": s["dt"]}
        for k, name in enumerate(BAND_NAMES + ["all"]):
            m = ok & ((bnd == k) if name != "all" else (bnd >= 0))
            mm = ((bnd == k) if name != "all" else (bnd >= 0))
            if not mm.any():
                continue
            W_ = w[m].sum()
            r = {**base, "band": name, "cells": int(mm.sum()), "fail_model": int((fm & mm).sum()),
                 "fail_arc": int((fa & mm).sum()),
                 "mass_frac_spurious": w[m & sp].sum() / W_ if W_ > 0 else np.nan,
                 "mass_frac_model_gt": w[m & (rho_m > THR)].sum() / W_ if W_ > 0 else np.nan,
                 "mass_frac_arc_gt": w[m & (rho_a > THR)].sum() / W_ if W_ > 0 else np.nan,
                 "rho_model_med": np.nanmedian(rho_m[m]) if m.any() else np.nan,
                 "rho_model_p95": np.nanpercentile(rho_m[m], 95) if m.any() else np.nan,
                 "rho_model_max": np.nanmax(rho_m[m]) if m.any() else np.nan,
                 "rho_arc_med": np.nanmedian(rho_a[m]) if m.any() else np.nan,
                 "rho_arc_max": np.nanmax(rho_a[m]) if m.any() else np.nan,
                 "n_spurious": int((m & sp).sum())}
            if (m & sp).any():
                j = np.where(m & sp)[0]
                r["spurious_x_mm_med"] = float(np.median(x[idx][j]) * 1e3)
                r["spurious_y_mm_med"] = float(np.median(y[idx][j]) * 1e3)
                r["spurious_y_mm_min"] = float(np.min(y[idx][j]) * 1e3)
                r["spurious_y_mm_max"] = float(np.max(y[idx][j]) * 1e3)
                u, c = np.unique(sp_m[j], return_counts=True)
                r["spurious_mode_species"] = " ".join(f"{SP[q]}:{n}" for q, n in
                                                      sorted(zip(u, c), key=lambda z: -z[1])[:3] if q >= 0)
            rows.append(r)
        all_ = rows[-1]
        print(f"[{model} {case} t+{rel} ms] {len(idx)} cells, fail model {fm.sum()} arc {fa.sum()}, "
              f"spurious mass frac {all_['mass_frac_spurious']:.4f} (model>thr {all_['mass_frac_model_gt']:.4f}, "
              f"arc>thr {all_['mass_frac_arc_gt']:.4f}), {time.time() - t0:.0f} s", flush=True)
        pd.DataFrame(rows).to_csv(out_csv, index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
