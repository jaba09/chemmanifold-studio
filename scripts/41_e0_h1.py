#!/usr/bin/env python3
"""E0 analysis of H1: predicted flame-speed error P = sum_k s_k beta_k vs observed Case B front drift.

Inputs: results/e0/sk_runs/res_phi1.00_*.txt (scripts/40, ARC22 band sensitivities, phi 1.0 = Case B),
        results/e0/band_bias.csv (e0/s2_bands.py), results/e0/outcomes.csv (e0/s1_outcomes.py).
For every model and own-field time t: P(t) = sum_k s_k beta_k(t) (own coupled fields, Case B).
Compare with the front shift (axis, signed; + = downstream) at the matching and at the next saved time, and with
the mean |one-step HRR error| on the reference fields (the G0c-like baseline). Spearman rank correlations.
Writes results/e0/h1_table.csv and prints the verdict against the thresholds pre-registered in docs/experiments/LOG.md.
  python3 scripts/41_e0_h1.py [--front-col COL] [--time-col COL]
"""
import argparse, glob, os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results", "e0")


def sk_table(phi="1.00"):
    rows = {}
    for f in glob.glob(os.path.join(R, "sk_runs", f"res_phi{phi}_*.txt")):
        a = np.loadtxt(f)
        rows[(a[1], a[2], round(a[3], 3))] = a[4]
    out = []
    for lo, hi in sorted({(k[0], k[1]) for k in rows}):
        if (lo, hi, 0.1) in rows and (lo, hi, -0.1) in rows:
            out.append((lo, hi, np.log(rows[(lo, hi, 0.1)] / rows[(lo, hi, -0.1)]) / 0.2))
    return pd.DataFrame(out, columns=["T_lo", "T_hi", "s_k"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--front-col", default=None)
    ap.add_argument("--time-col", default="t_rel_ms")
    a = ap.parse_args()
    sk = sk_table()
    sk = sk[(sk.T_lo > 0) & (sk.T_hi < 5000)]
    print("s_k (phi 1.0):\n", sk.round(4).to_string(index=False), "\nsum", round(sk.s_k.sum(), 4))
    bb = pd.read_csv(os.path.join(R, "band_bias.csv"))
    bb = bb[(bb.case == "B") & (bb.band != "all")].merge(sk, on=["T_lo", "T_hi"], how="left")
    bb["contrib"] = bb.s_k * bb.beta_HRR
    own = bb[bb.field_set == "own"].groupby(["model", "t_rel_ms"]).contrib.sum().rename("P").reset_index()
    ref = bb[bb.field_set != "own"].groupby("model").apply(
        lambda d: np.average(np.abs(d.beta_HRR.fillna(0)), weights=d.HRR_arc_W.abs())).rename("ref_abs_err").reset_index()
    oc = pd.read_csv(os.path.join(R, "outcomes.csv"))
    oc = oc[oc.case == "B"] if "case" in oc else oc
    fc = a.front_col or next(c for c in oc.columns if "front" in c.lower() and "axis" in c.lower())
    print("front column:", fc)
    tab = own.merge(oc[["model", a.time_col, fc]], on=["model", a.time_col], how="left").merge(ref, on="model", how="left")
    tab.to_csv(os.path.join(R, "h1_table.csv"), index=False)
    for t, d in tab.dropna(subset=[fc]).groupby(a.time_col):
        if len(d) < 5:
            continue
        rP = spearmanr(d.P, d[fc]).correlation
        rG = spearmanr(d.ref_abs_err, d[fc].abs()).correlation
        sign = np.mean(np.sign(-d.P) == np.sign(d[fc]))  # slower flame (P < 0) -> front moves downstream (+)
        print(f"t = {t} ms, n = {len(d)}: Spearman(P, drift) = {rP:+.2f} [H1 needs >= 0.8 in |rho|]; "
              f"sign match {sign:.0%} [>= 90%]; Spearman(ref |err|, |drift|) = {rG:+.2f} [H1 expects < 0.5]")


if __name__ == "__main__":
    main()
