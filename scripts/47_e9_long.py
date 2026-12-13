#!/usr/bin/env python3
"""E9 scoring (docs/experiments/LOG.md section "E9"): long legs of the E2f ensemble c0123 vs BASE (E2 e0123, E6 legs).

  python scripts/47_e9_long.py [OUT_DIR=results/e9]

Reads /home/ubuntu/runs/e6/legs (caseB_{e9,base}_10ms/anal, caseA25_{e9,base}_full) and budget/*.json (scripts/34).
Case B, every saved ms 51-60 ms: front y(T = 1500 K) at x = 0 (axis), 1, 1.8 mm vs the ARC22 reference fronts of
tools/leg_gate.py (axis shift = front(x=0) - 3.975 mm; max shift = max over the 3 x), HRR / ARC22 (leg_gate), Tmax and
its change vs the ARC22 start field (caseB_smoke50 0.05 s). Case A, at the ARC22 control times 0.305-0.325 s
(caseA_arc22_ctrl_fix_ascii): hot |dT| (V-weighted, cells hot in either field; scoreA.py), flame base (lowest axial x
with T > 1500 K) and hot volume Vhot vs the control, slope of hot |dT| over 15-25 ms (least squares, K/ms).
Writes e9_caseB.csv, e9_caseA.csv, e9_metrics.json, e9_verdicts.csv.
"""
import json, os, re, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
L = "/home/ubuntu/runs/e6/legs"; BUD = "/home/ubuntu/runs/e6/budget"; COV = "/home/ubuntu/runs/covloop"
FREF = np.array([3.975, 2.675, 1.225]); HREF = 4540.0; OUT_NO_REF = 6.7710903325e-05
CTRL_T = ["0.305", "0.31", "0.315", "0.32", "0.325"]


def rd(p):
    s = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    return np.array(s[m.end():].split(None, int(m.group(1)))[:int(m.group(1))], float)


def caseB(lab):
    x, y = rd(f"{COV}/caseB_anal/0.001/Cx"), rd(f"{COV}/caseB_anal/0.001/Cy")
    xs = np.unique(np.round(x, 10)); V = rd(f"{COV}/caseB_moe_hrr/anal/0.052/V")
    T0max = rd(f"{COV}/nobudget/caseB_smoke50_ref/0.05/T").max()
    rows = []
    for t in [f"{v:g}" for v in np.round(np.arange(0.051, 0.0605, 0.001), 3)]:
        d = f"{L}/caseB_{lab}_10ms/anal/{t}"
        if not os.path.exists(f"{d}/T"):
            continue
        T, Q = rd(f"{d}/T"), rd(f"{d}/Qdot")
        f = []
        for xc in (0, 1e-3, 1.8e-3):
            sel = np.isclose(x, xs[np.argmin(abs(xs - xc))]); o = np.argsort(y[sel])
            f.append(y[sel][o][np.argmax(T[sel][o] > 1500)] * 1e3)
        f = np.array(f)
        rows.append({"model": lab, "t_ms": round((float(t) - 0.05) * 1e3, 1), "front_axis_mm": f[0],
                     "axis_shift_mm": f[0] - FREF[0], "max_shift_mm": float(np.abs(f - FREF).max()),
                     "hrr_ratio": float((Q * V).sum() / 50e-6 / HREF), "Tmax": float(T.max()), "dTmax": float(T.max() - T0max)})
    return rows


def caseA(lab):
    V = rd(f"{COV}/caseA_diag/0.3075/V"); x = rd(f"{COV}/caseA_diag/0.3075/Cx")
    rows = []
    for t in CTRL_T:
        p = f"{L}/caseA25_{lab}_full/{t}/T"
        if not os.path.exists(p):
            continue
        f, c = rd(p), rd(f"{COV}/caseA_arc22_ctrl_fix_ascii/{t}/T")
        e = (f > 1500) | (c > 1500)
        hf, hc = f > 1500, c > 1500
        rows.append({"model": lab, "t_ms": round((float(t) - 0.3) * 1e3, 1),
                     "hot_dT_K": float((np.abs(f - c)[e] * V[e]).sum() / V[e].sum()),
                     "Vhot_ratio": float(V[hf].sum() / V[hc].sum()),
                     "base_mm": float(x[hf].min() * 1e3) if hf.any() else np.nan, "base_ctrl_mm": float(x[hc].min() * 1e3),
                     "Tmax": float(f.max()), "Tmax_ctrl": float(c.max())})
    return rows


def bj(n):
    p = f"{BUD}/{n}.json"
    return json.load(open(p)) if os.path.exists(p) else None


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results" / "e9"); out.mkdir(parents=True, exist_ok=True)
    B = pd.DataFrame(caseB("e9") + caseB("base")); A = pd.DataFrame(caseA("e9") + caseA("base"))
    if len(A):
        A["base_rel"] = A.base_mm / A.base_ctrl_mm - 1
    B.to_csv(out / "e9_caseB.csv", index=False); A.to_csv(out / "e9_caseA.csv", index=False)
    M = {}
    b9, b0 = B[B.model == "e9"], B[B.model == "base"]
    a9, a0 = (A[A.model == "e9"], A[A.model == "base"]) if len(A) else (A, A)
    if len(b9) and (b9.t_ms == 10).any():
        M["B_axis_shift_10ms"] = float(b9[b9.t_ms == 10].axis_shift_mm.iloc[0])
        M["B_max_abs_axis_shift_5_10ms"] = float(b9[b9.t_ms >= 5].axis_shift_mm.abs().max())
        M["B_max_abs_axis_shift_all"] = float(b9.axis_shift_mm.abs().max())
        M["B_hrr_min"], M["B_hrr_max"] = float(b9.hrr_ratio.min()), float(b9.hrr_ratio.max())
        M["B_max_shift_10ms"] = float(b9[b9.t_ms == 10].max_shift_mm.iloc[0])
        M["B_dTmax_10ms"] = float(b9[b9.t_ms == 10].dTmax.iloc[0])
    if len(b0) and (b0.t_ms == 10).any():
        M["B_base_axis_shift_10ms"] = float(b0[b0.t_ms == 10].axis_shift_mm.iloc[0])
        M["B_base_max_shift_10ms"] = float(b0[b0.t_ms == 10].max_shift_mm.iloc[0])
    if len(a9) and (a9.t_ms == 25).any():
        r = a9[a9.t_ms == 25].iloc[0]
        M["A_hot_dT_25ms"] = float(r.hot_dT_K); M["A_Vhot_ratio_25ms"] = float(r.Vhot_ratio); M["A_base_rel_25ms"] = float(r.base_rel)
        s = a9[a9.t_ms >= 15]
        if len(s) >= 2:
            M["A_dT_slope_15_25_K_per_ms"] = float(np.polyfit(s.t_ms, s.hot_dT_K, 1)[0])
        M["A_hot_dT_max"] = float(a9.hot_dT_K.max()); M["A_Vhot_ratio_min"] = float(a9.Vhot_ratio.min())
    if len(a0) and (a0.t_ms == 25).any():
        M["A_base_hot_dT_25ms"] = float(a0[a0.t_ms == 25].hot_dT_K.iloc[0])
    for lab in ("e9", "base"):
        d = bj(f"caseB_{lab}_10ms")
        if d and "0.06" in d:
            r = d["0.06"]
            M[f"NO_{lab}_B_own_hot_ratio"] = r["S_NO_moe_hot"] / r["S_NO_arc_hot"]
            if r.get("outlet_mass_flow_kg_s_per_m"):
                M[f"NO_{lab}_B_outlet_rel"] = r["F_NO_out"] / r["outlet_mass_flow_kg_s_per_m"] / OUT_NO_REF - 1
        d = bj(f"caseA25_{lab}")
        if d and "0.31" in d:
            M[f"NO_{lab}_A_own_hot_ratio_0.31"] = d["0.31"]["S_NO_moe_hot"] / d["0.31"]["S_NO_arc_hot"]
        for c, t in (("B", "0.05"), ("A", "0.31")):
            d = bj(f"ref_{c}_{lab}")
            if d and t in d:
                M[f"NO_{lab}_ref{c}_hot_ratio"] = d[t]["S_NO_moe_hot"] / d[t]["S_NO_arc_hot"]
    g = M.get
    V = []
    if g("B_axis_shift_10ms") is None:
        V.append(("E9-a", "pending", ""))
    else:
        ref = g("B_max_abs_axis_shift_all") > 0.6 or g("B_hrr_min") < 0.8 or g("B_hrr_max") > 1.2
        sup = abs(g("B_axis_shift_10ms")) <= 0.3 and g("B_max_abs_axis_shift_5_10ms") <= 0.3 and g("B_hrr_min") >= 0.9 and g("B_hrr_max") <= 1.1
        V.append(("E9-a", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"axis shift 10 ms {g('B_axis_shift_10ms'):+.3f} mm, max abs 5-10 ms {g('B_max_abs_axis_shift_5_10ms'):.3f}, all {g('B_max_abs_axis_shift_all'):.3f}; HRR {g('B_hrr_min'):.3f}-{g('B_hrr_max'):.3f}"))
    if g("A_hot_dT_25ms") is None:
        V.append(("E9-b", "pending", ""))
    else:
        ref = g("A_hot_dT_max") > 30 or g("A_Vhot_ratio_min") < 0.9
        sup = g("A_hot_dT_25ms") <= 20 and (g("A_dT_slope_15_25_K_per_ms") or 0) < 0.5 and abs(g("A_base_rel_25ms")) <= 0.02 and abs(g("A_Vhot_ratio_25ms") - 1) <= 0.02
        V.append(("E9-b", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"hot |dT| 25 ms {g('A_hot_dT_25ms'):.1f} K (max {g('A_hot_dT_max'):.1f}), slope 15-25 ms {g('A_dT_slope_15_25_K_per_ms'):.2f} K/ms, base {100 * g('A_base_rel_25ms'):+.1f} %, Vhot {g('A_Vhot_ratio_25ms'):.3f}"))
    if None in (g("B_axis_shift_10ms"), g("B_base_axis_shift_10ms"), g("A_hot_dT_25ms"), g("A_base_hot_dT_25ms")):
        V.append(("E9-c", "pending", ""))
    else:
        rb = abs(g("B_axis_shift_10ms")) / max(abs(g("B_base_axis_shift_10ms")), 1e-9); ra = g("A_hot_dT_25ms") / g("A_base_hot_dT_25ms")
        M["E9c_ratio_B"], M["E9c_ratio_A"] = rb, ra
        V.append(("E9-c", "refuted" if (rb > 1.25 or ra > 1.25) else ("supported" if (rb <= 1.1 and ra <= 1.1) else "not supported"),
                  f"B |axis shift| 10 ms E9 {abs(g('B_axis_shift_10ms')):.3f} vs BASE {abs(g('B_base_axis_shift_10ms')):.3f} mm (x{rb:.2f}); A hot |dT| 25 ms {g('A_hot_dT_25ms'):.1f} vs {g('A_base_hot_dT_25ms'):.1f} K (x{ra:.2f})"))
    V.append(("E9-d", "reported", "; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_e9"))))
    json.dump(M, open(out / "e9_metrics.json", "w"), indent=1)
    with open(out / "e9_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(B.round(3).to_string()); print(A.round(3).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
