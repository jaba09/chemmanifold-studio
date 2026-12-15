#!/usr/bin/env python3
"""E10b scoring (docs/experiments/LOG.md section "E10b", pre-registered 31c5c9e). Read-only on models, flames, legs.

  python scripts/50_e10b_score.py [OUT_DIR=results/e10b]

Same measurements as scripts/49_e10_score.py (E10), for label e10b (ensemble b0123, singles b0..b3), each read against
E9 (E2f c0123, label e9) and E10 (a0123, label e10):
- Case A 25 ms (/home/ubuntu/runs/e6/legs/caseA25_e10b_full) and Case B 10 ms (caseB_e10b_10ms/anal): the E9
  per-time metrics of scripts/47_e9_long.py (caseA / caseB, unchanged);
- bench x = S_L / 0.356314 - 1 (/home/ubuntu/runs/e10b/bench/<name>_p10/summary.json), paired with E2f c_i and E10 a_i;
- Case B 2 ms legs of b0..b3 and b0123 (leg_gate.py: max front shift, final HRR ratio), paired with E10 a_i;
- NO (w-nox 0): scripts/34 budgets caseA25_e10b / caseB_e10b_10ms / ref_{A,B}_e10b in /home/ubuntu/runs/e6/budget.
Verdict rules (LOG E10b; where the wording leaves a choice, the stricter reading is used for both "supported" and
"refuted"):
  E10b-a supported if |axis shift| <= 0.15 mm at every saved ms, HRR ratio 0.9-1.1 at every saved ms and bench
         ensemble |x| <= 0.10; refuted if |axis shift| > 0.55 mm at any saved ms or HRR ratio outside 0.8-1.2 at any
         saved ms; otherwise "not supported".
  E10b-b supported if hot |dT| at 25 ms <= 20 K, Vhot at 25 ms >= 0.95 and |base shift| at 25 ms <= 0.1 mm;
         refuted if hot |dT| at 25 ms >= 32.8 K (E9) or Vhot < 0.91 (E9) at any saved time; otherwise "not supported".
  E10b-c reported.
Writes e10b_caseA.csv, e10b_caseB.csv, e10b_models.csv, e10b_metrics.json, e10b_verdicts.csv.
"""
import importlib.util, json, os, re, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
_s = importlib.util.spec_from_file_location("e9s", ROOT / "scripts" / "47_e9_long.py")
e9 = importlib.util.module_from_spec(_s); _s.loader.exec_module(e9)
X = "/home/ubuntu/runs/e10b"; X10 = "/home/ubuntu/runs/e10"; SL_REF = 0.356314
C_X = {"c0": 0.060, "c1": -0.279, "c2": -0.028, "c3": -0.078, "c0123": -0.045}   # E2f (LOG E8/E9)
LABS = ("e10b", "e10", "e9", "base")


def bench_x(root, name):
    p = f"{root}/bench/{name}_p10/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p)).get("S_L")
    return None if s is None else s / SL_REF - 1


def gate(root, lab, name):
    p = f"{root}/legs/caseB_{lab}_{name}_2ms/gate.txt"
    if not os.path.exists(p):
        return None, None
    m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([\d.]+)", open(p).read())
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def f3(v, fmt="+.3f"):
    return "n/a" if v is None or (isinstance(v, float) and np.isnan(v)) else format(v, fmt)


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results" / "e10b"); out.mkdir(parents=True, exist_ok=True)
    A = pd.DataFrame(sum((e9.caseA(l) for l in LABS), []))
    B = pd.DataFrame(sum((e9.caseB(l) for l in LABS), []))
    if len(A):
        A["base_rel"] = A.base_mm / A.base_ctrl_mm - 1; A["base_shift_mm"] = A.base_mm - A.base_ctrl_mm
    A.to_csv(out / "e10b_caseA.csv", index=False); B.to_csv(out / "e10b_caseB.csv", index=False)
    rows = []
    for i in list(range(4)) + ["0123"]:
        b, a, c = f"b{i}", f"a{i}", f"c{i}"
        sh, hr = gate(X, "e10b", b); sha, hra = gate(X10, "e10", a)
        rows.append({"model": b, "x": bench_x(X, b), "x_E2f": C_X[c], "x_E10": bench_x(X10, a),
                     "caseB2ms_shift_mm": sh, "caseB2ms_hrr": hr, "E10_caseB2ms_shift_mm": sha, "E10_caseB2ms_hrr": hra})
    Lm = pd.DataFrame(rows); Lm.to_csv(out / "e10b_models.csv", index=False)
    M = {}
    for lab in LABS:
        a = A[A.model == lab] if len(A) else A
        if len(a) and (a.t_ms == 25).any():
            r = a[a.t_ms == 25].iloc[0]
            M[f"A_{lab}_hot_dT_25ms"] = float(r.hot_dT_K); M[f"A_{lab}_Vhot_25ms"] = float(r.Vhot_ratio)
            M[f"A_{lab}_base_shift_mm_25ms"] = float(r.base_shift_mm); M[f"A_{lab}_base_rel_25ms"] = float(r.base_rel)
            s = a[a.t_ms >= 15]
            M[f"A_{lab}_slope_15_25"] = float(np.polyfit(s.t_ms, s.hot_dT_K, 1)[0])
            M[f"A_{lab}_Vhot_min"] = float(a.Vhot_ratio.min()); M[f"A_{lab}_hot_dT_max"] = float(a.hot_dT_K.max())
        b = B[B.model == lab] if len(B) else B
        if len(b) and (b.t_ms == 10).any():
            M[f"B_{lab}_axis_shift_10ms"] = round(float(b[b.t_ms == 10].axis_shift_mm.iloc[0]), 6)
            M[f"B_{lab}_max_abs_axis_shift"] = round(float(b.axis_shift_mm.abs().max()), 6)   # fronts are on a 0.05 mm grid; round off float noise (0.55 was 0.5500000000000003 > 0.55)
            M[f"B_{lab}_hrr_min"], M[f"B_{lab}_hrr_max"] = float(b.hrr_ratio.min()), float(b.hrr_ratio.max())
            M[f"B_{lab}_n_ms"] = int(len(b))
    xs = Lm.set_index("model")
    ex = [xs.x[f"b{i}"] for i in range(4)]
    if all(v is not None and not pd.isna(v) for v in ex):
        M["x_singles"] = [float(v) for v in ex]; M["x_meanabs"] = float(np.mean(np.abs(ex))); M["x_sd"] = float(np.std(ex, ddof=1))
        M["x_meanabs_E2f"] = float(np.mean([abs(C_X[f"c{i}"]) for i in range(4)]))
        ea = [xs.x_E10[f"b{i}"] for i in range(4)]
        if all(v is not None for v in ea):
            M["x_meanabs_E10"] = float(np.mean(np.abs(ea)))
        M["x_paired_diff_vs_E2f"] = [float(ex[i] - C_X[f"c{i}"]) for i in range(4)]
        M["absx_paired_diff_vs_E2f"] = [float(abs(ex[i]) - abs(C_X[f"c{i}"])) for i in range(4)]
        M["absx_paired_diff_vs_E10"] = [float(abs(ex[i]) - abs(ea[i])) for i in range(4)] if all(v is not None for v in ea) else None
    if xs.x.get("b0123") is not None and not pd.isna(xs.x.get("b0123")):
        M["ens_x"] = float(xs.x["b0123"])
    for lab in ("e10b", "e10", "e9"):
        d = e9.bj(f"caseA25_{lab}")
        if d and "0.31" in d:
            M[f"NO_{lab}_A_own_hot_ratio_0.31"] = d["0.31"]["S_NO_moe_hot"] / d["0.31"]["S_NO_arc_hot"]
        d = e9.bj(f"caseB_{lab}_10ms")
        if d and "0.06" in d:
            r = d["0.06"]; M[f"NO_{lab}_B_own_hot_ratio"] = r["S_NO_moe_hot"] / r["S_NO_arc_hot"]
            if r.get("outlet_mass_flow_kg_s_per_m"):
                M[f"NO_{lab}_B_outlet_rel"] = r["F_NO_out"] / r["outlet_mass_flow_kg_s_per_m"] / e9.OUT_NO_REF - 1
        for c, t in (("B", "0.05"), ("A", "0.31")):
            d = e9.bj(f"ref_{c}_{lab}")
            if d and t in d:
                M[f"NO_{lab}_ref{c}_hot_ratio"] = d[t]["S_NO_moe_hot"] / d[t]["S_NO_arc_hot"]
    g = M.get; V = []
    if g("B_e10b_axis_shift_10ms") is None or g("ens_x") is None:
        V.append(("E10b-a", "pending", ""))
    else:
        ref = g("B_e10b_max_abs_axis_shift") > 0.55 or g("B_e10b_hrr_min") < 0.8 or g("B_e10b_hrr_max") > 1.2
        sup = (g("B_e10b_max_abs_axis_shift") <= 0.15 and g("B_e10b_hrr_min") >= 0.9 and g("B_e10b_hrr_max") <= 1.1
               and abs(g("ens_x")) <= 0.10)
        V.append(("E10b-a", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"b0123 Case B axis shift 10 ms {f3(g('B_e10b_axis_shift_10ms'))} mm (max abs {f3(g('B_e10b_max_abs_axis_shift'), '.3f')}; "
                  f"E10 a0123 {f3(g('B_e10_axis_shift_10ms'))}, E9 c0123 {f3(g('B_e9_axis_shift_10ms'))}), HRR "
                  f"{f3(g('B_e10b_hrr_min'), '.3f')}-{f3(g('B_e10b_hrr_max'), '.3f')} (E10 {f3(g('B_e10_hrr_min'), '.3f')}-"
                  f"{f3(g('B_e10_hrr_max'), '.3f')}, E9 {f3(g('B_e9_hrr_min'), '.3f')}-{f3(g('B_e9_hrr_max'), '.3f')}), "
                  f"{g('B_e10b_n_ms')} saved ms; bench ens x {f3(g('ens_x'))} (E10 {f3(xs.x_E10['b0123'])}, E2f {C_X['c0123']:+.3f})"))
    if g("A_e10b_hot_dT_25ms") is None:
        V.append(("E10b-b", "pending", ""))
    else:
        ref = g("A_e10b_hot_dT_25ms") >= 32.8 or g("A_e10b_Vhot_min") < 0.91
        sup = (g("A_e10b_hot_dT_25ms") <= 20 and g("A_e10b_Vhot_25ms") >= 0.95 and abs(g("A_e10b_base_shift_mm_25ms")) <= 0.1)
        V.append(("E10b-b", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"b0123 Case A hot |dT| 25 ms {g('A_e10b_hot_dT_25ms'):.1f} K (E9 {f3(g('A_e9_hot_dT_25ms'), '.1f')}, E10 "
                  f"{f3(g('A_e10_hot_dT_25ms'), '.1f')}), slope 15-25 ms {g('A_e10b_slope_15_25'):.2f} K/ms, Vhot 25 ms "
                  f"{g('A_e10b_Vhot_25ms'):.3f} (min {g('A_e10b_Vhot_min'):.3f}; E9 {f3(g('A_e9_Vhot_25ms'), '.3f')}, E10 "
                  f"{f3(g('A_e10_Vhot_25ms'), '.3f')}), base shift {g('A_e10b_base_shift_mm_25ms'):+.3f} mm (E9 "
                  f"{f3(g('A_e9_base_shift_mm_25ms'))}, E10 {f3(g('A_e10_base_shift_mm_25ms'))})"))
    d = "; ".join(f"{r.model} x {f3(r.x)} (E2f {r.x_E2f:+.3f}, E10 {f3(r.x_E10)}), 2 ms leg {r.caseB2ms_shift_mm} mm / HRR "
                  f"{r.caseB2ms_hrr} (E10 {r.E10_caseB2ms_shift_mm} / {r.E10_caseB2ms_hrr})" for r in Lm.itertuples())
    if "x_meanabs" in M:
        d += f"; singles mean |x| {M['x_meanabs']:.3f} (E2f {M['x_meanabs_E2f']:.3f}, E10 {f3(M.get('x_meanabs_E10'), '.3f')}), sd {M['x_sd']:.3f}"
    d += "; " + "; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_"))
    V.append(("E10b-c", "reported", d))
    json.dump(M, open(out / "e10b_metrics.json", "w"), indent=1)
    with open(out / "e10b_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(Lm.to_string()); print(A.round(3).to_string()); print(B.round(3).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
