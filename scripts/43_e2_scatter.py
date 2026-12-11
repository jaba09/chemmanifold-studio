#!/usr/bin/env python3
"""E2 (training-run scatter vs shared bias), pre-registered in docs/experiments/LOG.md section "E2" (commit fee72da).

Inputs (sim1, /home/ubuntu/runs/e2): bench/bench1d_summary.jsonl (premixed phi 1.0 at COVLOOP numerics; one line per
model r0..r7 and per ensemble eXYZ = blend mean of members X, Y, Z...), legs/caseB_e2_<name>_2ms/gate.txt (Case B 2 ms).
x = S_L / S_L,ARC22 - 1 with S_L,ARC22 = 0.356314 m/s (bench ARC22 run at the same numerics, E1).
  E2-a  mean of x_M^2 over all subsets of size M (M = 1: 8 singles, 2: 28, 4: 70, 8: 1) fitted by sb^2 + ss^2 / M
        (OLS on the 4 group means vs 1/M); R^2 of that fit; bootstrap CI (2000 resamples of the subsets within each M,
        the single M = 8 value kept fixed).
  E2-b  sb^2 - ss^2 / 8 with the same bootstrap CI.
  E2-c  the 9 new models (r0..r7 + e01234567): predicted fail = |x| > 0.35; Case B fail = max front shift > 1 mm or
        HRR ratio at 2 ms < 0.5; number classified correctly.
  E2-d  Spearman(|R_CH3| on the Case B reference snapshot, |x|) over r0..r7 (metrics of scripts/42_h9_radicals.py).
  E2-e  Spearman(e_RZ (unsigned H/O/OH one-step error) on the bench reference state, |x|) over r0..r7.
Writes results/e2/{models.csv, subsets.csv, bands.csv, scores.csv}.
  E0_LIB=libe0_v3.so OMP_NUM_THREADS=1 python scripts/43_e2_scatter.py [--np 1] [--score-only]
"""
import argparse, importlib.util, json, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
E = os.environ.get("E2_ROOT", "/home/ubuntu/runs/e2")
OUT = os.path.join(ROOT, "results", "e2")
SL_ARC = 0.356314
THR = 0.35


def h9():
    spec = importlib.util.spec_from_file_location("h9", os.path.join(ROOT, "scripts", "42_h9_radicals.py"))
    m = importlib.util.module_from_spec(spec); sys.modules["h9"] = m; spec.loader.exec_module(m); return m


def bench_table():
    rows = {}
    for line in open(os.path.join(E, "bench", "bench1d_summary.jsonl")):
        d = json.loads(line); n = d["case"]
        if n.endswith("_p10"):
            rows[n[:-4]] = d            # last line per case wins (reruns)
    out = []
    for n, d in rows.items():
        mem = [int(c) for c in n[1:]] if n.startswith("e") else [int(n[1:])]
        sl = d.get("S_L")
        out.append(dict(name=n, M=len(mem), members="".join(map(str, mem)), S_L=sl,
                        x=(sl / SL_ARC - 1) if sl is not None else np.nan, complete=d.get("complete"),
                        wall_s=d.get("wall_s"), rc=d.get("rc")))
    return pd.DataFrame(out).sort_values(["M", "members"]).reset_index(drop=True)


def leg_table():
    out = []
    for name in [f"r{i}" for i in range(8)] + ["e01234567"]:
        f = os.path.join(E, "legs", f"caseB_e2_{name}_2ms", "gate.txt")
        if not os.path.exists(f):
            continue
        s = open(f).read(); m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([-\d.]+) -> GATE (\w+)", s)
        if not m:
            out.append(dict(name=name, shift_mm=np.nan, hrr=np.nan, gate=None, caseB_fail=True)); continue
        sh, h = float(m.group(1)), float(m.group(2))
        out.append(dict(name=name, shift_mm=sh, hrr=h, gate=m.group(3), caseB_fail=bool(sh > 1.0 or h < 0.5)))
    return pd.DataFrame(out)


def fit(groups):
    """groups: {M: array of x_M}; OLS of mean x^2 on 1/M -> sb2, ss2, R^2"""
    Ms = np.array(sorted(groups)); y = np.array([np.mean(np.square(groups[M])) for M in Ms]); X = 1.0 / Ms
    A = np.stack([np.ones_like(X), X], 1); (sb2, ss2), *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ [sb2, ss2]; r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return sb2, ss2, r2, y


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--np", type=int, default=1)
    ap.add_argument("--score-only", action="store_true"); a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    b = bench_table(); lg = leg_table()
    b.to_csv(os.path.join(OUT, "subsets.csv"), index=False, float_format="%.6g")
    singles = b[b.M == 1].merge(lg, on="name", how="left")
    ens8 = b[b.M == 8].merge(lg, on="name", how="left")
    mods = pd.concat([singles, ens8], ignore_index=True)
    # E2-d / E2-e: one-step metrics of scripts/42 on the two ARC22 reference states
    bf = os.path.join(OUT, "bands.csv")
    H = h9()
    if not a.score_only:
        from multiprocessing import get_context
        jobs = [(f"r{i}", os.path.join(E, "models", f"r{i}", "chemmanifold_model.txt"), "abundance")
                for i in range(8) if os.path.exists(os.path.join(E, "models", f"r{i}", "chemmanifold_model.txt"))]
        rows = []
        for state in ("bench", "caseB"):
            if state == "bench":
                s, V = H.load_bench()
            else:
                s = H.load_state(H.CASEB_REF, "0.05"); V = H.mesh("B")[2]
            Ya, rcA = H.arc_ref(state, s, a.np)
            H._ST.update(s=s, V=V, Ya=Ya, okA=(rcA == 0), state=state)
            with get_context("fork").Pool(a.np) as pool:
                for rr in pool.imap_unordered(H.band_metrics, jobs):
                    rows += rr; print(f"{state} {rr[-1]['model']} e {rr[-1]['e']:.3f}", flush=True)
        pd.DataFrame(rows).to_csv(bf, index=False, float_format="%.6g")
    pm = H.per_model(pd.read_csv(bf), H.sk_table())
    one = pm[pm.state == "caseB"][["model", "R_CH3"]].rename(columns={"model": "name", "R_CH3": "R_CH3_caseB"}).merge(
        pm[pm.state == "bench"][["model", "e_RZ", "R", "R_CH3"]].rename(
            columns={"model": "name", "e_RZ": "e_RZ_bench", "R": "R_bench", "R_CH3": "R_CH3_bench"}), on="name", how="outer")
    mods = mods.merge(one, on="name", how="left")
    mods["pred_fail"] = mods.x.abs() > THR
    mods.to_csv(os.path.join(OUT, "models.csv"), index=False, float_format="%.6g")
    sc = []
    # E2-a / E2-b
    groups = {M: b[b.M == M].x.dropna().values for M in (1, 2, 4, 8) if (b[b.M == M].x.notna()).any()}
    if len(groups) >= 3:
        sb2, ss2, r2, y = fit(groups); rng = np.random.default_rng(0); bs = []
        for _ in range(2000):
            g = {M: (v[rng.integers(0, len(v), len(v))] if len(v) > 1 else v) for M, v in groups.items()}
            bs.append(fit(g)[:3])
        bs = np.array(bs); ci = lambda v: np.percentile(v, [2.5, 97.5])
        d = bs[:, 0] - bs[:, 1] / 8
        sc += [dict(test="E2-a", quantity="R^2 of E[x_M^2] = sb^2 + ss^2/M", n=sum(map(len, groups.values())),
                    value=r2, ci_lo=ci(bs[:, 2])[0], ci_hi=ci(bs[:, 2])[1]),
               dict(test="E2-a", quantity="sb^2", value=sb2, ci_lo=ci(bs[:, 0])[0], ci_hi=ci(bs[:, 0])[1]),
               dict(test="E2-a", quantity="ss^2", value=ss2, ci_lo=ci(bs[:, 1])[0], ci_hi=ci(bs[:, 1])[1]),
               dict(test="E2-a", quantity="sb", value=np.sign(sb2) * np.sqrt(abs(sb2))),
               dict(test="E2-a", quantity="ss", value=np.sign(ss2) * np.sqrt(abs(ss2)))]
        sc += [dict(test="E2-a", quantity=f"mean x_M^2, M={M} (n={len(groups[M])})", value=v) for M, v in zip(sorted(groups), y)]
        sc.append(dict(test="E2-b", quantity="sb^2 - ss^2/8", value=sb2 - ss2 / 8, ci_lo=ci(d)[0], ci_hi=ci(d)[1]))
    # E2-c
    c = mods.dropna(subset=["x", "caseB_fail"])
    sc.append(dict(test="E2-c", quantity="correct (|x|>0.35 vs Case B fail)", n=len(c),
                   value=int((c.pred_fail == c.caseB_fail.astype(bool)).sum())))
    # E2-d / E2-e
    s8 = mods[mods.M == 1].dropna(subset=["x"])
    for t, col in (("E2-d", "R_CH3_caseB"), ("E2-e", "e_RZ_bench")):
        d = s8.dropna(subset=[col]); v = d[col].abs()
        sc.append(dict(test=t, quantity=f"Spearman(|{col}|, |x|)", n=len(d),
                       value=spearmanr(v, d.x.abs()).correlation if len(d) > 2 else np.nan,
                       **(dict(zip(["ci_lo", "ci_hi"], H.boot_rho(v.values, d.x.abs().values))) if len(d) > 3 else {})))
    sc = pd.DataFrame(sc); sc.to_csv(os.path.join(OUT, "scores.csv"), index=False, float_format="%.4g")
    print(mods.round(4).to_string(index=False)); print(sc.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
