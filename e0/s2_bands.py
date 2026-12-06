#!/usr/bin/env python3
"""E0 step 2: band-wise one-step heat-release bias beta_k = sum_band(Qdot_model V) / sum_band(Qdot_ARC22 V) - 1 and
the same ratio for the CH4 O2 CO CO2 H2O H2 NO NO2 source terms, on
  (a) the ARC22 reference fields (Case B caseB_smoke50 at 48, 49, 50 ms; Case A flame_ext at 0.3 s), every model;
  (b) each model's own coupled fields (Case B 0.5, 1, 2, 10 ms; Case A 2.5, 5, 10 ms after the start, where saved).
Both one-step maps start from the same saved state (T, p, Y of every cell with T >= 300 K) over the flow step dt of
that save (deltaT in uniform/time; the plug-in sub-steps only beyond dt_max = 1 ms, never here):
  model: the userChemStep C core itself (fluent/udf/chemmanifold_core.c + chemmanifold_ensemble.c via e0/libe0.so:
         cm_advance / cme_advance, T_freeze 450 K, element projection, blend-mean ensembles, OOD flag-only);
  ARC22: the ARC22 C kernel (arc_rhs) integrated by CVODES BDF (rtol 1e-8, atol 1e-14, as scripts/34 with scipy),
         then arc_project of max(Y, 0) to the start element masses (as scripts/34 _arc).
Qdot = -sum h_f,k (Y'_k - Y_k) / dt * rho (298.15 K formation enthalpies, as the solver's Qdot); rho from p, T, Y.
Bands: T edges 300 450 600 800 1000 1200 1400 1600 1800 2000 2400 K (T >= 2400 K counted in the top band).
Cells where the ARC22 integration fails (CVODES error or FP exception) are skipped in both sums and counted.
  python e0/s2_bands.py [--np 2] [--only REGEX] [--posthoc]      (outputs under /home/ubuntu/runs/e0)
"""
import argparse, os, re, sys, time
from multiprocessing import get_context
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core
from legs import SP
from fieldsets import (BANDS, BAND_NAMES, HF, band_of, bilger, load_state, reference_sets, own_sets,
                       models_with_legs)

OUT = "/home/ubuntu/runs/e0"
SPEC = ("CH4", "O2", "CO", "CO2", "H2O", "H2", "NO", "NO2")
KS = [SP.index(s) for s in SPEC]
_ST = {}


def _arc_chunk(idx):
    s = _ST["s"]
    Yo = np.full((len(idx), 22), np.nan)
    rc = np.zeros(len(idx), int)
    for j, i in enumerate(idx):
        try:
            r, y, _, _ = core.arc_onestep(s["p"][i], s["dt"], s["Y"][i], s["T"][i])
        except Exception:
            r, y = -99, None
        rc[j] = r
        if r == 0 and np.all(np.isfinite(y)):
            Yo[j] = y
        elif r == 0:
            rc[j] = 2
    return idx, Yo, rc


def arc_all(s, cells, npr):
    _ST["s"] = s
    chunks = np.array_split(cells, max(1, len(cells) // 200))
    Yo = np.full((len(s["T"]), 22), np.nan)
    rc = np.full(len(s["T"]), -1)
    with get_context("fork").Pool(npr) as pool:
        for idx, y, r in pool.imap_unordered(_arc_chunk, chunks):
            Yo[idx], rc[idx] = y, r
    return Yo, rc


def arc_cached(key, s, cells, npr):
    f = f"{OUT}/cells/arc_{key}.npz"
    if os.path.exists(f):
        d = np.load(f)
        return d["Yo"].astype(float), d["rc"]
    Yo, rc = arc_all(s, cells, npr)
    np.savez_compressed(f, Yo=Yo, rc=rc)
    return Yo, rc


def sources(s, Yo, V):
    w = (s["rho"] * V / s["dt"])[:, None]
    R = w * (Yo - s["Y"])                          # kg/s per cell
    Q = -(R * HF).sum(1)                           # W per cell
    return Q, R[:, KS]


def band_rows(base, s, V, Qm, Rm, Qa, Ra, ok):
    b = band_of(s["T"])
    rows = []
    for k, name in enumerate(BAND_NAMES):
        m = ok & (b == k)
        r = {**base, "band": name, "T_lo": BANDS[k], "T_hi": BANDS[k + 1], "cells": int(m.sum()),
             "mass_kg": float((s["rho"][m] * V[m]).sum()), "HRR_model_W": float(Qm[m].sum()),
             "HRR_arc_W": float(Qa[m].sum())}
        r["beta_HRR"] = r["HRR_model_W"] / r["HRR_arc_W"] - 1 if r["HRR_arc_W"] != 0 else np.nan
        for j, sp in enumerate(SPEC):
            a_, m_ = Ra[m, j].sum(), Rm[m, j].sum()
            r[f"ratio_{sp}"] = m_ / a_ if a_ != 0 else np.nan
            r[f"R_{sp}_arc"] = a_
        rows.append(r)
    m = ok & (b >= 0)
    tot = {**base, "band": "all", "T_lo": BANDS[0], "T_hi": BANDS[-1], "cells": int(m.sum()),
           "mass_kg": float((s["rho"][m] * V[m]).sum()), "HRR_model_W": float(Qm[m].sum()), "HRR_arc_W": float(Qa[m].sum())}
    tot["beta_HRR"] = tot["HRR_model_W"] / tot["HRR_arc_W"] - 1
    for j, sp in enumerate(SPEC):
        a_, m_ = Ra[m, j].sum(), Rm[m, j].sum()
        tot[f"ratio_{sp}"] = m_ / a_ if a_ != 0 else np.nan
        tot[f"R_{sp}_arc"] = a_
    rows.append(tot)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--np", type=int, default=2)
    ap.add_argument("--only", help="regex on model label")
    ap.add_argument("--skip-own", action="store_true")
    a = ap.parse_args()
    os.makedirs(f"{OUT}/cells", exist_ok=True)
    from fieldsets import mesh
    meshes = {c: mesh(c) for c in ("A", "B")}
    models = models_with_legs()
    if a.only:
        models = {k: v for k, v in models.items() if re.search(a.only, k)}
    sur = {}

    def get_sur(mf):
        if mf not in sur:
            sur[mf] = core.Surrogate(mf)
        return sur[mf]

    out_csv = f"{OUT}/band_bias.csv"
    done = pd.read_csv(out_csv) if os.path.exists(out_csv) else pd.DataFrame()
    have = set(zip(done.get("model", []), done.get("case", []), done.get("field_set", []), done.get("time", [])))
    rows = done.to_dict("records")

    def flush():
        pd.DataFrame(rows).to_csv(out_csv, index=False, float_format="%.6g")

    # (a) reference fields
    for case, fs, lab, d, t in reference_sets():
        s = None
        for model, (mf, cases) in sorted(models.items()):
            if (model, case, fs, float(t)) in have:
                continue
            if s is None:
                t0 = time.time()
                s = load_state(d, t)
                cells = np.where(s["T"] >= BANDS[0])[0]
                Ya, rca = arc_cached(f"{case}_{lab}", s, cells, a.np)
                okA = (rca == 0)
                Qa, Ra = sources(s, np.where(okA[:, None], Ya, s["Y"]), meshes[case][2])
                print(f"[ref {case} {lab}] {len(cells)} cells, ARC22 failures {(~okA[cells]).sum()}, "
                      f"{time.time() - t0:.0f} s", flush=True)
            sm = get_sur(mf)
            Ym, To, rcm, ns = sm.advance(s["T"], s["p"], s["dt"], s["Y"])
            ok = okA & (rcm == 0) & (s["T"] >= BANDS[0])
            Qm, Rm = sources(s, Ym, meshes[case][2])
            base = {"model": model, "case": case, "field_set": fs, "source": lab, "time": float(t), "t_rel_ms": np.nan,
                    "dt": s["dt"], "arc_fail": int((~okA[cells]).sum()), "model_fail": int((rcm[cells] != 0).sum()),
                    "in_leg_case": case in cases}
            rows += band_rows(base, s, meshes[case][2], Qm, Rm, Qa, Ra, ok)
            np.savez_compressed(f"{OUT}/cells/s2_{model.replace('/', '__')}_{case}_{lab}.npz",
                                idx=cells.astype(np.int32), Qm=Qm[cells].astype(np.float32),
                                Qa=Qa[cells].astype(np.float32), Rm=Rm[cells].astype(np.float32),
                                Ra=Ra[cells].astype(np.float32), ok=ok[cells])
            r = rows[-1]
            print(f"  {model:24s} {case} {lab}: total beta_HRR {r['beta_HRR']:+.3f}", flush=True)
        flush()
    if a.skip_own:
        return
    # (b) own coupled fields
    for model, mf, case, leg, d, t, rel in own_sets():
        if model not in models or (model, case, "own", float(t)) in have:
            continue
        t0 = time.time()
        s = load_state(d, t)
        cells = np.where(s["T"] >= BANDS[0])[0]
        Ya, rca = arc_all(s, cells, a.np)
        okA = rca == 0
        Qa, Ra = sources(s, np.where(okA[:, None], Ya, s["Y"]), meshes[case][2])
        Ym, To, rcm, ns = get_sur(mf).advance(s["T"], s["p"], s["dt"], s["Y"])
        ok = okA & (rcm == 0) & (s["T"] >= BANDS[0])
        Qm, Rm = sources(s, Ym, meshes[case][2])
        base = {"model": model, "case": case, "field_set": "own", "source": leg, "time": float(t), "t_rel_ms": rel,
                "dt": s["dt"], "arc_fail": int((~okA[cells]).sum()), "model_fail": int((rcm[cells] != 0).sum()),
                "in_leg_case": True}
        rows += band_rows(base, s, meshes[case][2], Qm, Rm, Qa, Ra, ok)
        np.savez_compressed(f"{OUT}/cells/s2_{model.replace('/', '__')}_{case}_own_{t}.npz",
                            idx=cells.astype(np.int32), Qm=Qm[cells].astype(np.float32), Qa=Qa[cells].astype(np.float32),
                            Rm=Rm[cells].astype(np.float32), Ra=Ra[cells].astype(np.float32), ok=ok[cells],
                            Yarc=Ya[cells].astype(np.float32), rca=rca[cells].astype(np.int16))
        r = rows[-1]
        print(f"[own] {model:24s} {case} {leg} t+{rel} ms: {len(cells)} cells, ARC22 fail {base['arc_fail']}, "
              f"total beta_HRR {r['beta_HRR']:+.3f} ({time.time() - t0:.0f} s)", flush=True)
        flush()


if __name__ == "__main__":
    main()
