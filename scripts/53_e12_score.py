#!/usr/bin/env python3
"""E12 scoring (docs/experiments/LOG.md section "E12 stronger chained-step (rollout) training", pre-registered f5651b5).
Read-only on models, flames and legs.

  python scripts/53_e12_score.py [OUT_DIR=results/e12]

- ensemble d0123 (label e12): Case A 25 ms (/home/ubuntu/runs/e6/legs/caseA25_e12_full) and Case B 10 ms
  (caseB_e12_10ms/anal) with the E9 per-time metrics (scripts/47_e9_long.caseA / caseB, unchanged), next to E9 (E2f
  c0123, label e9) and E11b M8 (label e11m8); NO budgets caseA25_e12 / caseB_e12_10ms / ref_{A,B}_e12 (scripts/34);
- bench x = S_L / 0.356314 - 1 (/home/ubuntu/runs/e12/bench/<name>_p10/summary.json) for d0..d3 and d0123;
- own-flame median NN distance, cells 1400-2400 K of each bench flame (t = 0.01 s): the E2f scorer
  (results/e2f/scripts/scores.py, features standardised with E2 r0's x_mu/x_sd, tree on 200k rng(0) states of the
  training set; E12 trains on the same D6 set as E2f, so the same tree). The E2f c_i are recomputed with the same tree
  as a check against results/e2f/flame_distance.csv;
- 2 ms Case B gate per single run (leg_gate.py; fail = shift > 1 mm or HRR < 0.5);
- offline losses: runs/e12/offline/offline_e12.csv and offline_e2f.csv (scripts/52_e12_offline.py);
- training time per run (train.log of runs/e12/models/d_i vs runs/e2f/models/c_i).
Verdict rules (LOG E12; as E11, where the wording leaves a choice the stricter reading is used for both "supported"
and "refuted"; float noise rounded off):
  E12-a supported if hot |dT| at 25 ms <= 20 K, slope of hot |dT| over 15-25 ms < 0.2 K/ms and Vhot >= 0.95 at every
        saved time; refuted if hot |dT| >= 32.8 K or Vhot < 0.91 at any saved time.
  E12-b supported if |axis shift| <= 0.15 mm and HRR ratio 0.9-1.1 at every saved ms; refuted if |axis shift|
        > 0.55 mm at any saved ms or HRR ratio outside 0.8-1.2 at any saved ms.
  E12-c supported if ensemble |x| <= 0.10; refuted if > 0.20.
  E12-d supported if sd of x over d0..d3 <= 0.10; refuted if >= 0.144.
  Otherwise inconclusive. E12-e reported.
Writes e12_caseA.csv, e12_caseB.csv, e12_models.csv, e12_offline.csv, e12_metrics.json, e12_verdicts.csv.
"""
import importlib.util, json, os, re, sys
from datetime import datetime
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def _load(name, file):
    s = importlib.util.spec_from_file_location(name, ROOT / "scripts" / file)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


e9 = _load("e9s", "47_e9_long.py")
e11 = _load("e11s", "51_e11_score.py")
e8 = _load("e8s", "46_e8_score.py")          # read_flame (foam reader of the E0 tools)
from chemmanifold.moe import raw_features

X = "/home/ubuntu/runs/e12"; E2F = "/home/ubuntu/runs/e2f"; COV = "/home/ubuntu/runs/covloop"; SL_REF = 0.356314
C_X = {"c0": 0.060, "c1": -0.279, "c2": -0.028, "c3": -0.078}; C_ENS_X = -0.045; C_SD = 0.144
LABS = ("e12", "e9", "e11m8")


def bench_x(root, name):
    p = f"{root}/bench/{name}_p10/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p)).get("S_L")
    return None if s is None else s / SL_REF - 1


def gate(root, pre, name):
    p = f"{root}/legs/caseB_{pre}_{name}_2ms/gate.txt"
    if not os.path.exists(p):
        return None, None
    m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([\d.]+)", open(p).read())
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def train_hours(log):
    if not os.path.exists(log):
        return None
    t = [l[:8] for l in open(log) if re.match(r"\d\d:\d\d:\d\d \[moe\]", l)]
    if len(t) < 2:
        return None
    a, b = (datetime.strptime(v, "%H:%M:%S") for v in (t[0], t[-1]))
    return round(((b - a).total_seconds() % 86400) / 3600, 2)


def dist_tree():
    D = {k: [] for k in ("T", "Y")}
    for it in (1, 2, 3, 4, 6):
        d = np.load(f"{COV}/iter{it}/pairs_seeded.npz", allow_pickle=True)
        for k in D:
            D[k].append(d[k])
    D = {k: np.concatenate(v) for k, v in D.items()}
    sel = np.sort(np.random.default_rng(0).choice(len(D["T"]), 200000, replace=False))
    a0 = np.load("/home/ubuntu/runs/e2/models/r0/moe.npz")
    f = lambda T, Y: (raw_features(T, Y) - a0["x_mu"]) / a0["x_sd"]
    return cKDTree(f(D["T"][sel], D["Y"][sel])), f


def flame_dist(tree, f, d):
    if not os.path.isdir(d):
        return None
    s = e8.read_flame(d); m = (s["T"] >= 1400) & (s["T"] < 2400)
    return float(np.median(tree.query(f(s["T"][m], s["Y"][m]))[0]))


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results" / "e12"); out.mkdir(parents=True, exist_ok=True)
    tree, f = dist_tree()
    rows = []
    for i in range(4):
        d, c = f"d{i}", f"c{i}"
        sh, hr = gate(X, "e12", d); csh, chr_ = gate(E2F, "e2f", c)
        rows.append({"model": d, "x": bench_x(X, d), "x_paired_c": C_X[c],
                     "own_flame_dNN": flame_dist(tree, f, f"{X}/bench/{d}_p10/0.01"),
                     "own_flame_dNN_paired_c": flame_dist(tree, f, f"{E2F}/bench/{c}_p10/0.01"),
                     "caseB2ms_shift_mm": sh, "caseB2ms_hrr": hr,
                     "caseB2ms_fail": None if sh is None else bool(sh > 1.0 or hr < 0.5),
                     "caseB2ms_shift_mm_paired_c": csh, "caseB2ms_hrr_paired_c": chr_,
                     "train_h": train_hours(f"{X}/models/{d}/train.log"),
                     "train_h_paired_c": train_hours(f"{E2F}/models/{c}/train.log")})
    rows.append({"model": "d0123", "x": bench_x(X, "d0123"), "x_paired_c": C_ENS_X,
                 "own_flame_dNN": flame_dist(tree, f, f"{X}/bench/d0123_p10/0.01"),
                 "own_flame_dNN_paired_c": flame_dist(tree, f, f"{E2F}/bench/c0123_p10/0.01")})
    Mo = pd.DataFrame(rows); Mo.to_csv(out / "e12_models.csv", index=False)
    off = [pd.read_csv(p) for p in (f"{X}/offline/offline_e2f.csv", f"{X}/offline/offline_e12.csv") if os.path.exists(p)]
    Off = pd.concat(off) if off else pd.DataFrame()
    Off.to_csv(out / "e12_offline.csv", index=False)
    A = pd.DataFrame(sum((e9.caseA(l) for l in LABS), []))
    B = pd.DataFrame(sum((e9.caseB(l) for l in LABS), []))
    if len(A):
        A["base_rel"] = A.base_mm / A.base_ctrl_mm - 1; A["base_shift_mm"] = A.base_mm - A.base_ctrl_mm
    A.to_csv(out / "e12_caseA.csv", index=False); B.to_csv(out / "e12_caseB.csv", index=False)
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
            M[f"A_{lab}_n_t"] = int(len(a))
        b = B[B.model == lab] if len(B) else B
        if len(b) and (b.t_ms == 10).any():
            M[f"B_{lab}_axis_shift_10ms"] = round(float(b[b.t_ms == 10].axis_shift_mm.iloc[0]), 6)
            M[f"B_{lab}_max_abs_axis_shift"] = round(float(b.axis_shift_mm.abs().max()), 6)
            M[f"B_{lab}_hrr_min"], M[f"B_{lab}_hrr_max"] = float(b.hrr_ratio.min()), float(b.hrr_ratio.max())
            M[f"B_{lab}_n_ms"] = int(len(b))
    xs = [r["x"] for r in rows[:4]]
    if all(v is not None for v in xs):
        M["x_sd"] = float(np.std(xs, ddof=1)); M["x_meanabs"] = float(np.mean(np.abs(xs))); M["x_mean"] = float(np.mean(xs))
    M["x_c_sd"] = float(np.std(list(C_X.values()), ddof=1))
    if rows[4]["x"] is not None:
        M["x_d0123"] = float(rows[4]["x"])
    dd = [r["own_flame_dNN"] for r in rows[:4]]; dc = [r["own_flame_dNN_paired_c"] for r in rows[:4]]
    if all(v is not None for v in dd):
        M["dNN_mean"] = float(np.mean(dd))
    if all(v is not None for v in dc):
        M["dNN_c_mean"] = float(np.mean(dc))
    if len(Off):
        for col in [c for c in Off.columns if c.startswith(("onestep", "roll"))]:
            o = Off.set_index("model")[col]
            for g in ("c", "d"):
                v = [o.get(f"{g}{i}") for i in range(4)]
                if all(x is not None and not pd.isna(x) for x in v):
                    M[f"off_{g}_mean_{col}"] = float(np.mean(v))
    for lab in ("e12", "e9"):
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
    for leg in ("caseA25_e12", "caseB_e12_10ms"):
        M[f"wall_h_{leg}"] = e11.walltime(leg); M[f"shadow_{leg}"] = e11.shadow(leg)
    g = M.get; f3 = e11.f3; V = []
    # E12-a
    if g("A_e12_hot_dT_25ms") is None:
        va = "pending"
    else:
        ref = round(g("A_e12_hot_dT_max"), 6) >= 32.8 or round(g("A_e12_Vhot_min"), 6) < 0.91
        sup = (round(g("A_e12_hot_dT_25ms"), 6) <= 20.0 and g("A_e12_slope_15_25") < 0.2
               and round(g("A_e12_Vhot_min"), 6) >= 0.95)
        va = "refuted" if ref else ("supported" if sup else "inconclusive")
    V.append(("E12-a", va, "" if va == "pending" else
              f"hot |dT| 25 ms {g('A_e12_hot_dT_25ms'):.1f} K (max {g('A_e12_hot_dT_max'):.1f}; E9 {f3(g('A_e9_hot_dT_25ms'), '.1f')}, "
              f"M8 {f3(g('A_e11m8_hot_dT_25ms'), '.1f')}), slope 15-25 ms {g('A_e12_slope_15_25'):.2f} K/ms (E9 "
              f"{f3(g('A_e9_slope_15_25'), '.2f')}), Vhot 25 ms {g('A_e12_Vhot_25ms'):.3f} (min {g('A_e12_Vhot_min'):.3f}; E9 "
              f"{f3(g('A_e9_Vhot_25ms'), '.3f')}), base shift {g('A_e12_base_shift_mm_25ms'):+.3f} mm"))
    # E12-b
    if g("B_e12_axis_shift_10ms") is None:
        vb = "pending"
    else:
        ref = g("B_e12_max_abs_axis_shift") > 0.55 or g("B_e12_hrr_min") < 0.8 or g("B_e12_hrr_max") > 1.2
        sup = g("B_e12_max_abs_axis_shift") <= 0.15 and g("B_e12_hrr_min") >= 0.9 and g("B_e12_hrr_max") <= 1.1
        vb = "refuted" if ref else ("supported" if sup else "inconclusive")
    V.append(("E12-b", vb, "" if vb == "pending" else
              f"axis shift 10 ms {f3(g('B_e12_axis_shift_10ms'))} mm (max abs {g('B_e12_max_abs_axis_shift'):.3f}; E9 "
              f"{f3(g('B_e9_max_abs_axis_shift'), '.3f')}, M8 {f3(g('B_e11m8_max_abs_axis_shift'), '.3f')}), HRR "
              f"{g('B_e12_hrr_min'):.3f}-{g('B_e12_hrr_max'):.3f} (E9 {f3(g('B_e9_hrr_min'), '.3f')}-{f3(g('B_e9_hrr_max'), '.3f')}), "
              f"{g('B_e12_n_ms')} saved ms"))
    # E12-c
    if g("x_d0123") is None:
        V.append(("E12-c", "pending", ""))
    else:
        x = abs(g("x_d0123"))
        V.append(("E12-c", "refuted" if x > 0.20 else ("supported" if x <= 0.10 else "inconclusive"),
                  f"d0123 bench x {g('x_d0123'):+.3f} (E2f c0123 {C_ENS_X:+.3f})"))
    # E12-d
    if g("x_sd") is None:
        V.append(("E12-d", "pending", ""))
    else:
        sd = round(g("x_sd"), 6)
        V.append(("E12-d", "refuted" if sd >= 0.144 else ("supported" if sd <= 0.10 else "inconclusive"),
                  f"sd x over d0..d3 {g('x_sd'):.3f} (E2f c0..c3 {g('x_c_sd'):.3f}); x " +
                  ", ".join(f"{r['model']} {f3(r['x'])} (c {r['x_paired_c']:+.3f})" for r in rows[:4]) +
                  f"; mean |x| {g('x_meanabs'):.3f} (E2f 0.111)"))
    e = []
    for k in ("onestep_feat_mse", "onestep_feat_mse_T1400", "onestep_absdT_K", "roll24_train", "roll24_long", "roll24_ign",
              "roll200_long", "roll24_long_absdT_K", "roll200_long_absdT_K"):
        if g(f"off_d_mean_{k}") is not None and g(f"off_c_mean_{k}") is not None:
            e.append(f"{k} mean d {g(f'off_d_mean_{k}'):.4g} vs c {g(f'off_c_mean_{k}'):.4g} "
                     f"({g(f'off_d_mean_{k}') / g(f'off_c_mean_{k}'):.2f}x)")
    e.append("own-flame dNN " + ", ".join(f"{r['model']} {f3(r['own_flame_dNN'], '.2f')} (c {f3(r['own_flame_dNN_paired_c'], '.2f')})" for r in rows))
    e.append("Case B 2 ms " + ", ".join(f"{r['model']} {f3(r['caseB2ms_shift_mm'], '.2f')} mm HRR {f3(r['caseB2ms_hrr'], '.3f')}"
                                         f" (c {f3(r['caseB2ms_shift_mm_paired_c'], '.2f')} mm, {f3(r['caseB2ms_hrr_paired_c'], '.3f')})" for r in rows[:4]))
    e.append("training h " + ", ".join(f"{r['model']} {r['train_h']} (c {r['train_h_paired_c']})" for r in rows[:4]))
    e.append("; ".join(f"{k} {v:.3g}" for k, v in M.items() if k.startswith("NO_")))
    e.append("; ".join(f"{k} {v}" for k, v in M.items() if k.startswith(("wall_h_", "shadow_"))))
    V.append(("E12-e", "reported", "; ".join(e)))
    json.dump(M, open(out / "e12_metrics.json", "w"), indent=1)
    with open(out / "e12_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(Mo.round(3).to_string()); print(A.round(3).to_string()); print(B.round(3).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
