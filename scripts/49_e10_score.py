#!/usr/bin/env python3
"""E10 scoring (docs/experiments/LOG.md section "E10"). Read-only on models, flames and legs.

  python scripts/49_e10_score.py [OUT_DIR=results/e10]

- Case A 25 ms (a0123, /home/ubuntu/runs/e6/legs/caseA25_e10_full) and Case B 10 ms (caseB_e10_10ms/anal): the E9
  per-time metrics of scripts/47_e9_long.py (caseA / caseB, unchanged), side by side with E9 (E2f c0123) and BASE;
- bench x = S_L / 0.356314 - 1 (bench premixed phi 1.0, /home/ubuntu/runs/e10/bench/<name>_p10/summary.json) for
  a0..a3 and a0123, with the paired E2f c_i;
- Case B 2 ms legs of a0..a3 and a0123 (leg_gate.py: max front shift, final HRR ratio);
- NO (w-nox 0): scripts/34 budgets caseA25_e10 / caseB_e10_10ms / ref_{A,B}_e10 in /home/ubuntu/runs/e6/budget.
Verdict rules (LOG E10; where the LOG wording leaves a choice, the stricter reading for "refuted" is used):
  E10-a supported if hot |dT| at 25 ms <= 20 K, slope over 15-25 ms < 0.2 K/ms, Vhot at 25 ms >= 0.95 and
        |base - base_ctrl| at 25 ms <= 0.1 mm; refuted if hot |dT| at 25 ms >= 30 K or Vhot < 0.92 at any saved time;
  E10-b supported if |axis shift| at 10 ms <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms; refuted if the
        |axis shift| exceeds 0.55 mm at any saved ms or the HRR ratio leaves 0.8-1.2 at any saved ms;
  E10-c supported if ensemble |x| <= 0.10, refuted if > 0.20;
  otherwise "not supported". E10-d reported.
Writes e10_caseA.csv, e10_caseB.csv, e10_models.csv, e10_metrics.json, e10_verdicts.csv.
"""
import importlib.util, json, os, re, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
_s = importlib.util.spec_from_file_location("e9s", ROOT / "scripts" / "47_e9_long.py")
e9 = importlib.util.module_from_spec(_s); _s.loader.exec_module(e9)
X = "/home/ubuntu/runs/e10"; SL_REF = 0.356314
C_X = {"c0": 0.060, "c1": -0.279, "c2": -0.028, "c3": -0.078}; C_ENS_X = -0.045   # E2f (LOG E8/E9)


def bench_x(name):
    p = f"{X}/bench/{name}_p10/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p)).get("S_L")
    return None if s is None else s / SL_REF - 1


def gate(name):
    p = f"{X}/legs/caseB_e10_{name}_2ms/gate.txt"
    if not os.path.exists(p):
        return None, None
    m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([\d.]+)", open(p).read())
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results" / "e10"); out.mkdir(parents=True, exist_ok=True)
    A = pd.DataFrame(e9.caseA("e10") + e9.caseA("e9") + e9.caseA("base"))
    B = pd.DataFrame(e9.caseB("e10") + e9.caseB("e9") + e9.caseB("base"))
    if len(A):
        A["base_rel"] = A.base_mm / A.base_ctrl_mm - 1; A["base_shift_mm"] = A.base_mm - A.base_ctrl_mm
    A.to_csv(out / "e10_caseA.csv", index=False); B.to_csv(out / "e10_caseB.csv", index=False)
    rows = []
    for name in [f"a{i}" for i in range(4)] + ["a0123"]:
        sh, hr = gate(name)
        pc = "c0123" if name == "a0123" else "c" + name[1:]
        rows.append({"model": name, "x": bench_x(name), "paired": pc, "x_paired": C_ENS_X if pc == "c0123" else C_X[pc],
                     "caseB2ms_shift_mm": sh, "caseB2ms_hrr": hr})
    Lm = pd.DataFrame(rows); Lm.to_csv(out / "e10_models.csv", index=False)
    M = {}
    for lab in ("e10", "e9", "base"):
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
            M[f"B_{lab}_axis_shift_10ms"] = float(b[b.t_ms == 10].axis_shift_mm.iloc[0])
            M[f"B_{lab}_max_abs_axis_shift"] = float(b.axis_shift_mm.abs().max())
            M[f"B_{lab}_hrr_min"], M[f"B_{lab}_hrr_max"] = float(b.hrr_ratio.min()), float(b.hrr_ratio.max())
            M[f"B_{lab}_n_ms"] = int(len(b))
    xs = Lm.set_index("model")["x"]
    ex = [xs[f"a{i}"] for i in range(4)]
    if all(v is not None and not pd.isna(v) for v in ex):
        M["x_singles"] = [float(v) for v in ex]; M["x_meanabs"] = float(np.mean(np.abs(ex))); M["x_sd"] = float(np.std(ex, ddof=1))
    if xs.get("a0123") is not None and not pd.isna(xs.get("a0123")):
        M["ens_x"] = float(xs["a0123"])
    for lab in ("e10", "e9"):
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
    if g("A_e10_hot_dT_25ms") is None:
        V.append(("E10-a", "pending", ""))
    else:
        ref = g("A_e10_hot_dT_25ms") >= 30 or g("A_e10_Vhot_min") < 0.92
        sup = (g("A_e10_hot_dT_25ms") <= 20 and g("A_e10_slope_15_25") < 0.2 and g("A_e10_Vhot_25ms") >= 0.95
               and abs(g("A_e10_base_shift_mm_25ms")) <= 0.1)
        V.append(("E10-a", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"a0123 hot |dT| 25 ms {g('A_e10_hot_dT_25ms'):.1f} K (E9 c0123 {g('A_e9_hot_dT_25ms'):.1f}), slope 15-25 ms "
                  f"{g('A_e10_slope_15_25'):.2f} K/ms (E9 {g('A_e9_slope_15_25'):.2f}), Vhot 25 ms {g('A_e10_Vhot_25ms'):.3f} "
                  f"(min {g('A_e10_Vhot_min'):.3f}; E9 {g('A_e9_Vhot_25ms'):.3f}), base shift {g('A_e10_base_shift_mm_25ms'):+.3f} mm "
                  f"(E9 {g('A_e9_base_shift_mm_25ms'):+.3f})"))
    if g("B_e10_axis_shift_10ms") is None:
        V.append(("E10-b", "pending", ""))
    else:
        ref = g("B_e10_max_abs_axis_shift") > 0.55 or g("B_e10_hrr_min") < 0.8 or g("B_e10_hrr_max") > 1.2
        sup = abs(g("B_e10_axis_shift_10ms")) <= 0.15 and g("B_e10_hrr_min") >= 0.9 and g("B_e10_hrr_max") <= 1.1
        V.append(("E10-b", "refuted" if ref else ("supported" if sup else "not supported"),
                  f"a0123 axis shift 10 ms {g('B_e10_axis_shift_10ms'):+.3f} mm (max abs {g('B_e10_max_abs_axis_shift'):.3f}; "
                  f"E9 {g('B_e9_axis_shift_10ms'):+.3f}), HRR {g('B_e10_hrr_min'):.3f}-{g('B_e10_hrr_max'):.3f} "
                  f"(E9 {g('B_e9_hrr_min'):.3f}-{g('B_e9_hrr_max'):.3f}), {g('B_e10_n_ms')} saved ms"))
    if g("ens_x") is None:
        V.append(("E10-c", "pending", ""))
    else:
        e = abs(g("ens_x"))
        V.append(("E10-c", "refuted" if e > 0.20 else ("supported" if e <= 0.10 else "not supported"),
                  f"a0123 bench x {g('ens_x'):+.3f} (E2f c0123 {C_ENS_X:+.3f})"))
    d = "; ".join(f"{r.model} x {r.x if r.x is None else round(r.x, 3)} (paired {r.paired} {r.x_paired:+.3f}), 2 ms leg "
                  f"{r.caseB2ms_shift_mm} mm / HRR {r.caseB2ms_hrr}" for r in Lm.itertuples())
    d += "; " + "; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_"))
    V.append(("E10-d", "reported", d))
    json.dump(M, open(out / "e10_metrics.json", "w"), indent=1)
    with open(out / "e10_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(Lm.to_string()); print(A.round(3).to_string()); print(B.round(3).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
