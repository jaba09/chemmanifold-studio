#!/usr/bin/env python3
"""E0 step 5: effect of the post-hoc corrections on the band-wise heat-release bias, on the ARC22 reference fields.

Models: iter2/proj, iter4b/ens_s0123, iter5b/ens_noxb_s0123. For every cell with T >= 450 K (the plug-in's T_freeze;
colder cells are frozen in every variant) the one-step Y' is formed from the network rate R (CPUFastMoE.rate, the numpy
twin of the C core; ensembles: mean over members of each member's Y') in three variants:
  raw     Y' = Y + dt R                      (no clipping, no element projection)
  clip    Y' = max(Y + dt R, 0)              (positivity only)
  plugin  Y' = project_elements(Y, Y + dt R) (abundance-weighted active-set projection with max(., 0): the C core)
and beta_k = sum_band(Qdot V) / sum_band(Qdot_ARC22 V) - 1 with the ARC22 one-step map cached by step 2 (same cells,
same failures skipped). Also the per-band ratio for CH4 O2 CO CO2 H2O H2 NO NO2.
  python e0/s5_posthoc.py
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import core
from chemmanifold.moe import CPUFastMoE, project_elements
from fieldsets import BANDS, BAND_NAMES, HF, A22, band_of, load_state, reference_sets, mesh
from legs import R, SP
from s2_bands import SPEC, KS, sources

OUT = "/home/ubuntu/runs/e0"
MODELS = ["iter2/proj", "iter4b/ens_s0123", "iter5b/ens_noxb_s0123"]


def member_npz(label):
    mf = f"{R}/{label}/chemmanifold_model.txt"
    s = open(mf).read()
    if s.startswith("chemmanifold_ensemble"):
        return [l.split()[1].replace("chemmanifold_model.txt", "moe.npz") for l in s.splitlines() if l.startswith("member ")]
    return [f"{R}/{label}/moe.npz"]


def main():
    rows = []
    meshes = {c: mesh(c) for c in ("A", "B")}
    for case, fs, lab, d, t in reference_sets():
        f = f"{OUT}/cells/arc_{case}_{lab}.npz"
        if not os.path.exists(f):
            print(f"missing ARC22 cache {f}; run s2 first"); continue
        ca = np.load(f)
        okA = ca["rc"] == 0
        s = load_state(d, t)
        V = meshes[case][2]
        Qa, Ra = sources(s, np.where(okA[:, None], ca["Ya"] if "Ya" in ca else ca["Yo"], s["Y"]), V)
        act = np.where(s["T"] >= 450.0)[0]
        for model in MODELS:
            fast = [CPUFastMoE.load(p) for p in member_npz(model)]
            dt = np.full(len(act), s["dt"])
            Yv = {"raw": [], "clip": [], "plugin": []}
            for fm in fast:
                Rr, _ = fm.rate(s["T"][act], s["Y"][act], dt)
                Yc = s["Y"][act] + dt[:, None] * Rr
                Yv["raw"].append(Yc)
                Yv["clip"].append(np.maximum(Yc, 0.0))
                Yv["plugin"].append(project_elements(s["Y"][act], Yc, A22))
            for var, L in Yv.items():
                Yo = s["Y"].copy()
                Yo[act] = np.mean(L, 0)
                Qm, Rm = sources(s, Yo, V)
                b = band_of(s["T"])
                for k, name in enumerate(BAND_NAMES + ["all"]):
                    m = okA & ((b == k) if name != "all" else (b >= 0))
                    r = {"model": model, "case": case, "source": lab, "time": float(t), "variant": var, "band": name,
                         "cells": int(m.sum()), "HRR_model_W": Qm[m].sum(), "HRR_arc_W": Qa[m].sum()}
                    r["beta_HRR"] = r["HRR_model_W"] / r["HRR_arc_W"] - 1 if r["HRR_arc_W"] != 0 else np.nan
                    for j, sp in enumerate(SPEC):
                        a_ = Ra[m, j].sum()
                        r[f"ratio_{sp}"] = Rm[m, j].sum() / a_ if a_ != 0 else np.nan
                    rows.append(r)
            tot = {v: [r for r in rows if r["model"] == model and r["source"] == lab and r["variant"] == v
                       and r["band"] == "all"][0]["beta_HRR"] for v in Yv}
            print(f"{model:24s} {case} {lab}: total beta raw {tot['raw']:+.4f} clip {tot['clip']:+.4f} "
                  f"plugin {tot['plugin']:+.4f}", flush=True)
    df = pd.DataFrame(rows)
    # change vs the plug-in variant, per band
    key = ["model", "case", "source", "band"]
    pl = df[df.variant == "plugin"].set_index(key)["beta_HRR"]
    df["beta_minus_plugin"] = df.apply(lambda r: r["beta_HRR"] - pl.get(tuple(r[k] for k in key), np.nan), axis=1)
    df.to_csv(f"{OUT}/posthoc.csv", index=False, float_format="%.6g")
    print(f"wrote {OUT}/posthoc.csv ({len(df)} rows)")


if __name__ == "__main__":
    main()
