#!/usr/bin/env python3
"""E0 step 3 add-on (LOG amendment 6 Dec 12:20, E0-b secondary metric): mass fraction with excess growth
rho(J_model) - rho(J_ARC22) > 0.01, per model, case, time and band, from the step 3 per-cell files. Adds the column
mass_frac_excess_0p01 (and n_excess) to jacobian_summary.csv.
  python e0/s3_excess.py
"""
import glob, re, os
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fieldsets import BAND_NAMES

OUT = "/home/ubuntu/runs/e0"
d = pd.read_csv(f"{OUT}/jacobian_summary.csv")
d["mass_frac_excess_0p01"] = np.nan
d["n_excess"] = np.nan
for f in glob.glob(f"{OUT}/cells/s3_*.npz"):
    model, case, t = re.search(r"s3_(.+)_([AB])_([0-9.]+)\.npz$", f).groups()
    model = model.replace("__", "/")
    c = np.load(f, allow_pickle=True)
    ok = ~c["fail_m"] & ~c["fail_a"]
    ex = ok & (c["rho_m"] - c["rho_a"] > 0.01)
    for k, name in enumerate(BAND_NAMES + ["all"]):
        m = ok & ((c["band"] == k) if name != "all" else (c["band"] >= 0))
        sel = (d.model == model) & (d.case == case) & np.isclose(d.time, float(t)) & (d.band == name)
        if m.any() and sel.any():
            d.loc[sel, "mass_frac_excess_0p01"] = c["w"][m & ex].sum() / c["w"][m].sum()
            d.loc[sel, "n_excess"] = int((m & ex).sum())
d.to_csv(f"{OUT}/jacobian_summary.csv", index=False, float_format="%.6g")
print(d[d.band == "all"][["model", "case", "t_rel_ms", "mass_frac_spurious", "mass_frac_excess_0p01"]].round(3).to_string())
