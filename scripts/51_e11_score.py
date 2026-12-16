#!/usr/bin/env python3
"""E11 scoring (docs/experiments/LOG.md section "E11 mixed-architecture ensemble", pre-registered 437d36e).
Read-only on models, flames, legs.

  python scripts/51_e11_score.py [OUT_DIR=results/e11]

Same measurements as scripts/50_e10b_score.py / 47_e9_long.py, for the mixed ensembles M4a (label e11a) and M4b (e11b):
- Case A 25 ms (/home/ubuntu/runs/e6/legs/caseA25_e11{a,b}_full) and Case B 10 ms (caseB_e11{a,b}_10ms/anal): the E9
  per-time metrics (47_e9_long.caseA / caseB, unchanged), next to E9 (c0123, label e9) and ANNBENCH S5 ens_resfilm
  (/home/ubuntu/runs/annbench/s5/legs, same functions on its anal/ and _ascii fields);
- bench x = S_L / 0.356314 - 1 (/home/ubuntu/runs/e11/bench/<name>_p10/summary.json) for M4a, M4b, f0..f3 and the
  library control c0123_ctrl (E2f c0123 through the E11 lib; E2f value -0.045);
- NO (w-nox 0): scripts/34 budgets caseA25_e11x / caseB_e11x_10ms / ref_{A,B}_e11x in /home/ubuntu/runs/e6/budget;
- shadow DI (shadow.npz of each leg, as tools/leg_gate output) and wall time per leg.
Verdict rules (LOG E11; where the wording leaves a choice, the stricter reading is used for both "supported" and
"refuted", as E10b; front shifts and hot |dT| compared after rounding off float noise):
  E11-a (M4a Case A) supported if hot |dT| at 25 ms <= 26.3 K, slope of hot |dT| over 15-25 ms < 0.2 K/ms and
        Vhot >= 0.95 at every saved time; refuted if hot |dT| >= 32.8 K or Vhot < 0.91 at any saved time.
  E11-b (M4a Case B) supported if |axis shift| <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms; refuted if
        |axis shift| > 0.65 mm at any saved ms or HRR ratio outside 0.8-1.2 at any saved ms.
  E11-c (M4a bench) supported if |x| <= 0.10; refuted if |x| > 0.20.
  Otherwise "inconclusive" (between prediction and refutation threshold).
  E11-d supported if M4b gets the same verdicts as M4a on E11-a and E11-b; refuted if a verdict flips
        (supported <-> refuted); otherwise inconclusive.
  E11-e reported.
Writes e11_caseA.csv, e11_caseB.csv, e11_bench.csv, e11_metrics.json, e11_verdicts.csv.

E11b (LOG "E11b 8-member mixed ensemble", pre-registered 4a58032): `--e11b [OUT_DIR=results/e11b]` adds the M8 ensemble
(label e11m8, bench M8) to the same tables and writes e11b_*.csv/json with the E11b verdicts:
  E11b-a = the E11-a rule on e11m8; E11b-b = the E11-b rule with the prediction front <= 0.30 mm (M4b) instead of
  0.15 mm (refuted if > 0.65 mm or HRR outside 0.8-1.2); E11b-c = the E11-c rule on M8; E11b-d reported.
"""
import glob, importlib.util, json, os, re, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
_s = importlib.util.spec_from_file_location("e9s", ROOT / "scripts" / "47_e9_long.py")
e9 = importlib.util.module_from_spec(_s); _s.loader.exec_module(e9)
X = "/home/ubuntu/runs/e11"; S5 = "/home/ubuntu/runs/annbench/s5/legs"; SL_REF = 0.356314
X_E2F = {"c0123": -0.045}
E11B = "--e11b" in sys.argv
LABS = ("e11a", "e11b", "e11m8", "e9") if E11B else ("e11a", "e11b", "e9")


def bench_x(name):
    p = f"{X}/bench/{name}_p10/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p)).get("S_L")
    return None if s is None else s / SL_REF - 1


def caseA_s5():
    """47_e9_long.caseA on the S5 ens_resfilm fields (caseA25_ab_ens_resfilm_ascii)."""
    V = e9.rd(f"{e9.COV}/caseA_diag/0.3075/V"); x = e9.rd(f"{e9.COV}/caseA_diag/0.3075/Cx")
    rows = []
    for t in e9.CTRL_T:
        p = f"{S5}/caseA25_ab_ens_resfilm_ascii/{t}/T"
        if not os.path.exists(p):
            continue
        f, c = e9.rd(p), e9.rd(f"{e9.COV}/caseA_arc22_ctrl_fix_ascii/{t}/T")
        e = (f > 1500) | (c > 1500); hf, hc = f > 1500, c > 1500
        rows.append({"model": "s5_resfilm", "t_ms": round((float(t) - 0.3) * 1e3, 1),
                     "hot_dT_K": float((np.abs(f - c)[e] * V[e]).sum() / V[e].sum()),
                     "Vhot_ratio": float(V[hf].sum() / V[hc].sum()),
                     "base_mm": float(x[hf].min() * 1e3) if hf.any() else np.nan, "base_ctrl_mm": float(x[hc].min() * 1e3),
                     "Tmax": float(f.max()), "Tmax_ctrl": float(c.max())})
    return rows


def caseB_s5():
    L0 = e9.L; e9.L = S5
    try:
        r = e9.caseB("ab_ens_resfilm")
    finally:
        e9.L = L0
    for d in r:
        d["model"] = "s5_resfilm"
    return r


def shadow(leg):
    p = f"{e9.L}/{leg}/shadow.txt"
    return open(p).read().strip().splitlines()[-1] if os.path.exists(p) else None


def walltime(leg):
    p = f"{e9.L}/{leg}/log.walltime"
    if not os.path.exists(p):
        return None
    s = open(p).read()
    a, b = re.search(r"^start (\S+)", s, re.M), re.search(r"^end (\S+)", s, re.M)
    if not (a and b):
        return None
    from datetime import datetime
    return round((datetime.fromisoformat(b.group(1)) - datetime.fromisoformat(a.group(1))).total_seconds() / 3600, 2)


def f3(v, fmt="+.3f"):
    return "n/a" if v is None or (isinstance(v, float) and np.isnan(v)) else format(v, fmt)


def verdict_a(g, lab):
    if g(f"A_{lab}_hot_dT_25ms") is None:
        return "pending"
    ref = round(g(f"A_{lab}_hot_dT_max"), 6) >= 32.8 or round(g(f"A_{lab}_Vhot_min"), 6) < 0.91
    sup = (round(g(f"A_{lab}_hot_dT_25ms"), 6) <= 26.3 and g(f"A_{lab}_slope_15_25") < 0.2
           and round(g(f"A_{lab}_Vhot_min"), 6) >= 0.95)
    return "refuted" if ref else ("supported" if sup else "inconclusive")


def verdict_b(g, lab, pred=0.15):
    if g(f"B_{lab}_axis_shift_10ms") is None:
        return "pending"
    ref = g(f"B_{lab}_max_abs_axis_shift") > 0.65 or g(f"B_{lab}_hrr_min") < 0.8 or g(f"B_{lab}_hrr_max") > 1.2
    sup = g(f"B_{lab}_max_abs_axis_shift") <= pred and g(f"B_{lab}_hrr_min") >= 0.9 and g(f"B_{lab}_hrr_max") <= 1.1
    return "refuted" if ref else ("supported" if sup else "inconclusive")


def main():
    args = [a for a in sys.argv[1:] if a != "--e11b"]
    out = Path(args[0] if args else ROOT / "results" / ("e11b" if E11B else "e11")); out.mkdir(parents=True, exist_ok=True)
    pre = "e11b" if E11B else "e11"
    A = pd.DataFrame(sum((e9.caseA(l) for l in LABS), []) + caseA_s5())
    B = pd.DataFrame(sum((e9.caseB(l) for l in LABS), []) + caseB_s5())
    if len(A):
        A["base_rel"] = A.base_mm / A.base_ctrl_mm - 1; A["base_shift_mm"] = A.base_mm - A.base_ctrl_mm
    A.to_csv(out / f"{pre}_caseA.csv", index=False); B.to_csv(out / f"{pre}_caseB.csv", index=False)
    Bn = pd.DataFrame([{"model": n, "x": bench_x(n)} for n in ("M4a", "M4b") + (("M8",) if E11B else ()) + ("f0", "f1", "f2", "f3", "c0123_ctrl")])
    Bn.to_csv(out / f"{pre}_bench.csv", index=False)
    M = {}
    for lab in LABS + ("s5_resfilm",):
        a = A[A.model == lab] if len(A) else A
        if len(a) and (a.t_ms == 25).any():
            r = a[a.t_ms == 25].iloc[0]
            M[f"A_{lab}_hot_dT_25ms"] = float(r.hot_dT_K); M[f"A_{lab}_Vhot_25ms"] = float(r.Vhot_ratio)
            M[f"A_{lab}_base_shift_mm_25ms"] = float(r.base_shift_mm); M[f"A_{lab}_base_rel_25ms"] = float(r.base_rel)
            s = a[a.t_ms >= 15]
            M[f"A_{lab}_slope_15_25"] = float(np.polyfit(s.t_ms, s.hot_dT_K, 1)[0])
            M[f"A_{lab}_Vhot_min"] = float(a.Vhot_ratio.min()); M[f"A_{lab}_hot_dT_max"] = float(a.hot_dT_K.max())
            M[f"A_{lab}_n_t"] = int(len(a))
        b = B[B.model == lab] if len(B) else B
        if len(b) and (b.t_ms == 10).any():
            M[f"B_{lab}_axis_shift_10ms"] = round(float(b[b.t_ms == 10].axis_shift_mm.iloc[0]), 6)
            M[f"B_{lab}_max_abs_axis_shift"] = round(float(b.axis_shift_mm.abs().max()), 6)   # 0.05 mm grid: round off float noise
            M[f"B_{lab}_max_shift_10ms"] = round(float(b[b.t_ms == 10].max_shift_mm.iloc[0]), 6)
            M[f"B_{lab}_hrr_min"], M[f"B_{lab}_hrr_max"] = float(b.hrr_ratio.min()), float(b.hrr_ratio.max())
            M[f"B_{lab}_n_ms"] = int(len(b))
    for r in Bn.itertuples():
        if r.x is not None and not pd.isna(r.x):
            M[f"x_{r.model}"] = float(r.x)
    fx = [M.get(f"x_f{i}") for i in range(4)]
    if all(v is not None for v in fx):
        M["x_f_meanabs"] = float(np.mean(np.abs(fx))); M["x_f_sd"] = float(np.std(fx, ddof=1))
    for lab in LABS:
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
    for lab in [l for l in LABS if l != "e9"]:
        for leg in (f"caseA25_{lab}", f"caseB_{lab}_10ms"):
            M[f"wall_h_{leg}"] = walltime(leg); M[f"shadow_{leg}"] = shadow(leg)
    g = M.get; V = []
    va, vb = verdict_a(g, "e11a"), verdict_b(g, "e11a")
    va_b, vb_b = verdict_a(g, "e11b"), verdict_b(g, "e11b")
    M["verdict_A_e11a"], M["verdict_B_e11a"], M["verdict_A_e11b"], M["verdict_B_e11b"] = va, vb, va_b, vb_b

    def txtA(lab):
        return (f"hot |dT| 25 ms {g(f'A_{lab}_hot_dT_25ms'):.1f} K (max {g(f'A_{lab}_hot_dT_max'):.1f}; E9 "
                f"{f3(g('A_e9_hot_dT_25ms'), '.1f')}, S5 resfilm {f3(g('A_s5_resfilm_hot_dT_25ms'), '.1f')}), slope 15-25 ms "
                f"{g(f'A_{lab}_slope_15_25'):.2f} K/ms (E9 {f3(g('A_e9_slope_15_25'), '.2f')}, S5 {f3(g('A_s5_resfilm_slope_15_25'), '.2f')}), "
                f"Vhot 25 ms {g(f'A_{lab}_Vhot_25ms'):.3f} (min {g(f'A_{lab}_Vhot_min'):.3f}; E9 {f3(g('A_e9_Vhot_25ms'), '.3f')}, S5 "
                f"{f3(g('A_s5_resfilm_Vhot_25ms'), '.3f')}), base shift {g(f'A_{lab}_base_shift_mm_25ms'):+.3f} mm")

    def txtB(lab):
        return (f"axis shift 10 ms {f3(g(f'B_{lab}_axis_shift_10ms'))} mm (max abs {f3(g(f'B_{lab}_max_abs_axis_shift'), '.3f')}; "
                f"E9 {f3(g('B_e9_max_abs_axis_shift'), '.3f')}, S5 resfilm {f3(g('B_s5_resfilm_max_abs_axis_shift'), '.3f')}), HRR "
                f"{g(f'B_{lab}_hrr_min'):.3f}-{g(f'B_{lab}_hrr_max'):.3f} (E9 {f3(g('B_e9_hrr_min'), '.3f')}-{f3(g('B_e9_hrr_max'), '.3f')}, "
                f"S5 {f3(g('B_s5_resfilm_hrr_min'), '.3f')}-{f3(g('B_s5_resfilm_hrr_max'), '.3f')}), {g(f'B_{lab}_n_ms')} saved ms")
    if E11B:
        vm_a, vm_b = verdict_a(g, "e11m8"), verdict_b(g, "e11m8", pred=0.30)
        M["verdict_A_e11m8"], M["verdict_B_e11m8"] = vm_a, vm_b
        V.append(("E11b-a", vm_a, txtA("e11m8") + f"; M4a {va}, M4b {va_b}" if vm_a != "pending" else ""))
        V.append(("E11b-b", vm_b, txtB("e11m8") + f"; M4a max abs {f3(g('B_e11a_max_abs_axis_shift'), '.3f')} ({vb}), M4b "
                  f"{f3(g('B_e11b_max_abs_axis_shift'), '.3f')} ({vb_b})" if vm_b != "pending" else ""))
        if g("x_M8") is None:
            V.append(("E11b-c", "pending", ""))
        else:
            x = abs(g("x_M8"))
            V.append(("E11b-c", "refuted" if x > 0.20 else ("supported" if x <= 0.10 else "inconclusive"),
                      f"M8 bench x {g('x_M8'):+.3f} (M4a {f3(g('x_M4a'))}, M4b {f3(g('x_M4b'))}; E2f c0123 {X_E2F['c0123']:+.3f}; S4 ens_resfilm -0.116)"))
        d = "; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_"))
        d += "; " + "; ".join(f"{k} {v}" for k, v in M.items() if k.startswith(("wall_h_", "shadow_")))
        V.append(("E11b-d", "reported", d))
    V.append(("E11-a", va, txtA("e11a") if va != "pending" else ""))
    V.append(("E11-b", vb, txtB("e11a") if vb != "pending" else ""))
    if g("x_M4a") is None:
        V.append(("E11-c", "pending", ""))
    else:
        x = abs(g("x_M4a"))
        V.append(("E11-c", "refuted" if x > 0.20 else ("supported" if x <= 0.10 else "inconclusive"),
                  f"M4a bench x {g('x_M4a'):+.3f} (M4b {f3(g('x_M4b'))}; E2f c0123 {X_E2F['c0123']:+.3f}, through the E11 lib "
                  f"{f3(g('x_c0123_ctrl'))}; S4 ens_resfilm -0.116)"))
    if "pending" in (va, vb, va_b, vb_b):
        V.append(("E11-d", "pending", ""))
    else:
        flip = any({p, q} == {"supported", "refuted"} for p, q in ((va, va_b), (vb, vb_b)))
        same = va == va_b and vb == vb_b
        V.append(("E11-d", "refuted" if flip else ("supported" if same else "inconclusive"),
                  f"M4b: Case A {va_b} ({txtA('e11b')}); Case B {vb_b} ({txtB('e11b')}); M4a: A {va}, B {vb}"))
    d = "; ".join(f"x {r.model} {f3(r.x)}" for r in Bn.itertuples())
    if "x_f_meanabs" in M:
        d += f"; resfilm singles mean |x| {M['x_f_meanabs']:.3f}, sd {M['x_f_sd']:.3f}"
    d += "; " + "; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_"))
    d += "; " + "; ".join(f"{k} {v}" for k, v in M.items() if k.startswith(("wall_h_", "shadow_")))
    V.append(("E11-e", "reported", d))
    json.dump(M, open(out / f"{pre}_metrics.json", "w"), indent=1)
    with open(out / f"{pre}_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(Bn.to_string()); print(A.round(3).to_string()); print(B.round(3).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
