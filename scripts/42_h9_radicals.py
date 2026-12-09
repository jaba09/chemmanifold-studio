#!/usr/bin/env python3
"""H9 (radical pool) analysis, pre-registered in docs/experiments/LOG.md section "H9 radical pool".

Reference states (ARC22, fixed): (bench) the converged ARC22 1D premixed phi 1.0 flame at COVLOOP numerics
(25 um, maxDeltaT 1e-5, maxCo 0.4; rerun of /home/ubuntu/runs/bench1d/arc22_p10 into /home/ubuntu/runs/h9/arc22_p10_ref,
last save 0.01 s, its cell dt); (caseB) the Case B reference snapshot caseB_smoke50 at 0.05 s (its dt).
One step from the same state over the cell dt:
  model: plug-in C core (e0/libe0_v3.so, core.Surrogate; projection abundance = default, or uniform for the P-2 variants)
  ARC22: ARC22 C kernel + CVODES BDF + element projection (core.arc_onestep; Case B reused from the E0 cache
         /home/ubuntu/runs/e0/cells/arc_B_ref_0.05.npz, identical to E0 band_bias.csv).
Per model and T band k (cells where both steps succeeded, mass m = rho V):
  gamma_k = sum m (dY_H/W_H + dY_O/W_O + dY_OH/W_OH)_model / same for ARC22 - 1     (signed pool mole-increment bias)
  gamma_<s>_k the same for one species s (H O OH HO2 CH3 CH2O; exploratory)
  e_k = mass-weighted median over (cell, s in H O OH) of |dY_s,model - dY_s,ARC22| / |dY_s,ARC22|, cells with
        |dY_s,ARC22| > 1e-14; e_<s>_k per species
  beta_k = sum Qdot_model V / sum Qdot_ARC22 V - 1 (one-step heat-release bias, as e0/s2_bands.py)
Per model: R = sum_k s_k gamma_k / sum_k s_k over 1400-1600, 1600-1800, 1800-2000 K (s_k: ARC22 phi 1.0,
results/e0/sk_runs); P = sum_k s_k beta_k over all bands; R_<s> as R for one species.
Scores (primary state = bench): H9-a Spearman(|R|, |S_L err|) vs Spearman(|P|, |S_L err|), 23 models, bootstrap 95 % CI
(2000 resamples of models); H9-b sign(R) = sign(S_L err); H9-c |R| uniform > |R| abundance for the 6 P-2 models whose
bench |S_L err| rose; H9-x single-species ranking and Case B snapshot R vs Case B 2 ms max shift.
Writes results/h9/{bands.csv, models.csv, scores.csv, species_rank.csv}.
  E0_LIB=libe0_v3.so OMP_NUM_THREADS=1 python scripts/42_h9_radicals.py [--np 3] [--only-state caseB]
"""
import argparse, os, sys, time
os.environ.setdefault("E0_LIB", "libe0_v3.so")
os.environ.setdefault("OMP_NUM_THREADS", "1")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "e0"))
from multiprocessing import get_context
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import core, foam
from legs import SP, CASEB_REF
from fieldsets import BANDS, BAND_NAMES, HF, W, RU, band_of, load_state, mesh, models_with_legs

OUT = os.path.join(ROOT, "results", "h9")
BENCH = os.environ.get("H9_BENCH", "/home/ubuntu/runs/h9/arc22_p10_ref")
BENCH_T = os.environ.get("H9_BENCH_T", "0.01")
E0C = "/home/ubuntu/runs/e0/cells"
POOL = ("H", "O", "OH")
EXPL = ("H", "O", "OH", "HO2", "CH3", "CH2O")
IP = [SP.index(s) for s in POOL]
IX = [SP.index(s) for s in EXPL]
RZ = [(1400, 1600), (1600, 1800), (1800, 2000)]
P2 = ["iter4b/ens_s0123", "iter5b/ens_noxb_s0123", "iter4b/seed_s0", "iter4b/seed_s1", "iter4b/seed_s2",
      "iter4b/seed_s3", "iter4/elem_s0"]
_ST = {}


def sk_table():
    import importlib.util
    spec = importlib.util.spec_from_file_location("h1", os.path.join(ROOT, "scripts", "41_e0_h1.py"))
    h1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(h1)
    sk = h1.sk_table("1.00")
    return sk[(sk.T_lo > 0) & (sk.T_hi < 5000)].reset_index(drop=True)


def load_bench():
    d = os.path.join(BENCH, BENCH_T)
    T = foam.read_scalar(f"{d}/T"); p = foam.read_scalar(f"{d}/p")
    Y = np.maximum(np.stack([foam.read_scalar(f"{d}/{s}", len(T)) for s in SP], 1), 0.0)
    rho = p / (RU * T * (Y / W).sum(1))
    return {"T": T, "p": p, "Y": Y, "rho": rho, "dt": foam.deltaT(d)}, np.ones(len(T))   # uniform 1D grid: V = 1


def _arc_chunk(idx):
    s = _ST["s"]; Yo = np.full((len(idx), 22), np.nan); rc = np.zeros(len(idx), int)
    for j, i in enumerate(idx):
        try:
            r, y, _, _ = core.arc_onestep(s["p"][i], s["dt"], s["Y"][i], s["T"][i])
        except Exception:
            r, y = -99, None
        rc[j] = r if (r != 0 or np.all(np.isfinite(y))) else 2
        if rc[j] == 0:
            Yo[j] = y
    return idx, Yo, rc


def arc_ref(state, s, npr):
    if state == "caseB":
        a = np.load(f"{E0C}/arc_B_ref_0.05.npz"); return a["Yo"].astype(float), a["rc"]
    f = os.path.join(BENCH, f"h9_arc_onestep_{BENCH_T}.npz")
    if os.path.exists(f):
        a = np.load(f); return a["Yo"], a["rc"]
    _ST["s"] = s
    cells = np.where(s["T"] >= BANDS[0])[0]
    Yo = np.full((len(s["T"]), 22), np.nan); rc = np.full(len(s["T"]), -1)
    with get_context("fork").Pool(npr) as pool:
        for idx, y, r in pool.imap_unordered(_arc_chunk, np.array_split(cells, max(1, len(cells) // 50))):
            Yo[idx], rc[idx] = y, r
    np.savez_compressed(f, Yo=Yo, rc=rc)
    return Yo, rc


def wmedian(x, w):
    if len(x) == 0:
        return np.nan
    o = np.argsort(x); c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, 0.5 * c[-1])])


def band_metrics(job):
    model, mf, proj = job
    s, V, Ya, okA, state = _ST["s"], _ST["V"], _ST["Ya"], _ST["okA"], _ST["state"]
    sur = core.Surrogate(mf, projection={"abundance": 0, "uniform": 1}[proj])
    Ym, To, rcm, ns = sur.advance(s["T"], s["p"], s["dt"], s["Y"])
    ok = okA & (rcm == 0) & (s["T"] >= BANDS[0]) & np.all(np.isfinite(Ym), 1)
    m = s["rho"] * V
    dYm = Ym - s["Y"]; dYa = np.where(okA[:, None], Ya, s["Y"]) - s["Y"]
    Qm = -((m / s["dt"])[:, None] * dYm * HF).sum(1)
    Qa = -((m / s["dt"])[:, None] * dYa * HF).sum(1)
    b = band_of(s["T"]); rows = []
    for k, name in enumerate(BAND_NAMES + ["all"]):
        sel = ok & ((b == k) if name != "all" else (b >= 0))
        mk = m[sel]
        r = {"state": state, "model": model, "projection": proj, "band": name,
             "T_lo": BANDS[k] if name != "all" else BANDS[0], "T_hi": BANDS[k + 1] if name != "all" else BANDS[-1],
             "cells": int(sel.sum()), "mass": float(mk.sum()), "model_fail": int((rcm != 0).sum()),
             "dt": s["dt"]}
        pm = (mk[:, None] * dYm[sel][:, IP] / W[IP]).sum(); pa = (mk[:, None] * dYa[sel][:, IP] / W[IP]).sum()
        r["pool_model"], r["pool_arc"] = pm, pa
        # cancellation diagnostic (not part of the metric): net / gross ARC22 pool increment in the band
        r["pool_arc_gross"] = (mk * np.abs((dYa[sel][:, IP] / W[IP]).sum(1))).sum()
        r["pool_arc_net_over_gross"] = pa / r["pool_arc_gross"] if r["pool_arc_gross"] > 0 else np.nan
        r["gamma"] = pm / pa - 1 if pa != 0 else np.nan
        for s_, j in zip(EXPL, IX):
            a_ = (mk * dYa[sel][:, j]).sum(); m_ = (mk * dYm[sel][:, j]).sum()
            r[f"gamma_{s_}"] = m_ / a_ - 1 if a_ != 0 else np.nan
            da = dYa[sel][:, j]; dm = dYm[sel][:, j]; g = np.abs(da) > 1e-14
            r[f"e_{s_}"] = wmedian(np.abs(dm[g] - da[g]) / np.abs(da[g]), mk[g])
        xs, ws = [], []
        for j in IP:
            da = dYa[sel][:, j]; dm = dYm[sel][:, j]; g = np.abs(da) > 1e-14
            xs.append(np.abs(dm[g] - da[g]) / np.abs(da[g])); ws.append(mk[g])
        r["e"] = wmedian(np.concatenate(xs), np.concatenate(ws))
        r["HRR_model"], r["HRR_arc"] = float(Qm[sel].sum()), float(Qa[sel].sum())
        r["beta"] = r["HRR_model"] / r["HRR_arc"] - 1 if r["HRR_arc"] != 0 else np.nan
        rows.append(r)
    return rows


def per_model(bands, sk):
    b = bands[bands.band != "all"].merge(sk, on=["T_lo", "T_hi"], how="left")
    out = []
    for (state, model, proj), d in b.groupby(["state", "model", "projection"]):
        rz = d[[(lo, hi) in RZ for lo, hi in zip(d.T_lo, d.T_hi)]]
        r = {"state": state, "model": model, "projection": proj,
             "R": np.nansum(rz.s_k * rz.gamma) / rz.s_k.sum(),
             "P": np.nansum(d.s_k * d.beta),
             "e_RZ": np.nansum(rz.s_k * rz.e) / rz.s_k.sum()}
        for s_ in EXPL:
            r[f"R_{s_}"] = np.nansum(rz.s_k * rz[f"gamma_{s_}"]) / rz.s_k.sum()
            r[f"e_RZ_{s_}"] = np.nansum(rz.s_k * rz[f"e_{s_}"]) / rz.s_k.sum()
        out.append(r)
    return pd.DataFrame(out)


def boot_rho(x, y, n=2000, seed=0):
    rng = np.random.default_rng(seed); x, y = np.asarray(x), np.asarray(y); v = []
    for _ in range(n):
        i = rng.integers(0, len(x), len(x))
        if len(np.unique(x[i])) > 1 and len(np.unique(y[i])) > 1:
            v.append(spearmanr(x[i], y[i]).correlation)
    return np.percentile(v, [2.5, 97.5])


def boot_diff(x1, x2, y, n=2000, seed=1):
    rng = np.random.default_rng(seed); v = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        v.append(spearmanr(x1[i], y[i]).correlation - spearmanr(x2[i], y[i]).correlation)
    return np.percentile(v, [2.5, 97.5])


def score(mod):
    bm = pd.read_csv(os.path.join(ROOT, "results", "e1", "bench_models.csv"))
    bm = bm[bm.bench == "premixed"][["model", "projection", "S_L_rel_to_arc22"]].rename(columns={"S_L_rel_to_arc22": "SL_err"})
    pj = pd.read_csv(os.path.join(ROOT, "results", "e1", "projection.csv"))
    pj = pj[(pj.projection == "uniform") & pj.case.str.endswith("_p10")][["model", "projection", "S_L_rel_to_arc22"]]
    sl = pd.concat([bm, pj.rename(columns={"S_L_rel_to_arc22": "SL_err"})])
    oc = pd.read_csv(os.path.join(ROOT, "results", "e0", "outcomes.csv"))
    oc = oc[(oc.case == "B") & (oc.t_rel_ms == 2)].copy()
    oc["maxshift_2ms"] = oc[["shift_axis_mm", "shift_x1mm_mm", "shift_x1p8mm_mm"]].abs().max(axis=1)
    oc = oc.groupby("model").maxshift_2ms.first().reset_index()
    t = mod.merge(sl, on=["model", "projection"], how="left").merge(oc, on="model", how="left")
    rows, rank = [], []
    for state in sorted(t.state.unique()):
        d = t[(t.state == state) & (t.projection == "abundance")].dropna(subset=["SL_err"])
        y = d.SL_err.abs().values
        rR = spearmanr(d.R.abs(), y).correlation; rP = spearmanr(d.P.abs(), y).correlation
        ciR, ciP = boot_rho(d.R.abs(), y), boot_rho(d.P.abs(), y)
        ciD = boot_diff(d.R.abs().values, d.P.abs().values, y)
        sign = float(np.mean(np.sign(d.R) == np.sign(d.SL_err)))
        rows += [dict(state=state, test="H9-a", quantity="Spearman(|R|,|S_L err|)", n=len(d), value=rR, ci_lo=ciR[0], ci_hi=ciR[1]),
                 dict(state=state, test="H9-a", quantity="Spearman(|P|,|S_L err|)", n=len(d), value=rP, ci_lo=ciP[0], ci_hi=ciP[1]),
                 dict(state=state, test="H9-a", quantity="rho(|R|) - rho(|P|)", n=len(d), value=rR - rP, ci_lo=ciD[0], ci_hi=ciD[1]),
                 dict(state=state, test="H9-b", quantity="sign match R vs S_L err", n=len(d), value=sign),
                 dict(state=state, test="H9-a(extra)", quantity="Spearman(R,S_L err) signed", n=len(d),
                      value=spearmanr(d.R, d.SL_err).correlation),
                 dict(state=state, test="H9-a(extra)", quantity="Spearman(e_RZ,|S_L err|)", n=len(d),
                      value=spearmanr(d.e_RZ, y).correlation)]
        for s_ in EXPL:
            rank.append(dict(state=state, species=s_, n=len(d),
                             rho_abs=spearmanr(d[f"R_{s_}"].abs(), y).correlation,
                             rho_signed=spearmanr(d[f"R_{s_}"], d.SL_err).correlation,
                             sign_match=float(np.mean(np.sign(d[f"R_{s_}"]) == np.sign(d.SL_err))),
                             rho_e=spearmanr(d[f"e_RZ_{s_}"], y).correlation))
        dd = d.dropna(subset=["maxshift_2ms"])
        rows.append(dict(state=state, test="H9-x", quantity="Spearman(|R|, Case B 2 ms max shift)", n=len(dd),
                         value=spearmanr(dd.R.abs(), dd.maxshift_2ms).correlation,
                         **dict(zip(["ci_lo", "ci_hi"], boot_rho(dd.R.abs(), dd.maxshift_2ms)))))
        rows.append(dict(state=state, test="H9-x", quantity="Spearman(|P|, Case B 2 ms max shift)", n=len(dd),
                         value=spearmanr(dd.P.abs(), dd.maxshift_2ms).correlation))
        # H9-c
        u = t[(t.state == state) & t.model.isin(P2)].pivot(index="model", columns="projection", values=["R", "SL_err"])
        worse = u[u[("SL_err", "uniform")].abs() > u[("SL_err", "abundance")].abs()].index
        rises = int((u.loc[worse, ("R", "uniform")].abs() > u.loc[worse, ("R", "abundance")].abs()).sum())
        rows.append(dict(state=state, test="H9-c", quantity="|R| rises (uniform vs abundance) among P-2 models that got worse",
                         n=len(worse), value=rises))
    return t, pd.DataFrame(rows), pd.DataFrame(rank)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--np", type=int, default=3)
    ap.add_argument("--only-state", choices=["bench", "caseB"])
    ap.add_argument("--score-only", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    sk = sk_table()
    bf = os.path.join(OUT, "bands.csv")
    if not a.score_only:
        bm = pd.read_csv(os.path.join(ROOT, "results", "e1", "bench_models.csv"))
        models = sorted(bm[bm.bench == "premixed"].model.unique())
        mfs = {m: f"/home/ubuntu/runs/covloop/{m}/chemmanifold_model.txt" for m in models}
        jobs = [(m, mfs[m], "abundance") for m in models] + [(m, mfs[m], "uniform") for m in P2]
        old = pd.read_csv(bf) if os.path.exists(bf) else pd.DataFrame(columns=["state"])
        rows = old.to_dict("records")
        for state in (["bench", "caseB"] if not a.only_state else [a.only_state]):
            t0 = time.time()
            if state == "bench":
                s, V = load_bench()
            else:
                s = load_state(CASEB_REF, "0.05"); V = mesh("B")[2]
            Ya, rcA = arc_ref(state, s, a.np)
            _ST.update(s=s, V=V, Ya=Ya, okA=(rcA == 0), state=state)
            print(f"{state}: {len(s['T'])} cells, dt {s['dt']:.3g} s, ARC22 fails {(rcA[s['T'] >= 300] != 0).sum()} "
                  f"({time.time() - t0:.0f} s)", flush=True)
            rows = [r for r in rows if r["state"] != state]
            with get_context("fork").Pool(a.np) as pool:
                for rr in pool.imap_unordered(band_metrics, jobs):
                    rows += rr; r = rr[-1]
                    print(f"  {state} {r['model']:24s} {r['projection']:9s} gamma_all {r['gamma']:+.3f} "
                          f"beta_all {r['beta']:+.3f} e {r['e']:.3f}", flush=True)
            pd.DataFrame(rows).to_csv(bf, index=False, float_format="%.6g")
    bands = pd.read_csv(bf)
    mod = per_model(bands, sk)
    t, sc, rk = score(mod)
    t.to_csv(os.path.join(OUT, "models.csv"), index=False, float_format="%.6g")
    sc.to_csv(os.path.join(OUT, "scores.csv"), index=False, float_format="%.4g")
    rk.to_csv(os.path.join(OUT, "species_rank.csv"), index=False, float_format="%.4g")
    print(sk.round(4).to_string(index=False))
    print(t[["state", "model", "projection", "R", "P", "e_RZ", "SL_err", "maxshift_2ms"]].round(3).to_string(index=False))
    print(sc.round(3).to_string(index=False)); print(rk.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
