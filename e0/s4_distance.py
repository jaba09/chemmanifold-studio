#!/usr/bin/env python3
"""E0 step 4: distance of the step 3 cells to the model's own training inputs, and one-step error vs distance.

Training set of a model = what scripts/27_train_moe.py drew for it: the pair files of its training command
(general/pairs.npz first, then the seeded files of earlier iterations), rows with `excluded` dropped, and, with
--subset --subset-from-first, rng(seed).choice(n_first, n_sub) of the first file plus every row of the others. The
seeded files are identified from the 'subset:' line of the model's training log (rows from the first file + rows from
the others; the others are the cumulative iter1.. seeded files whose row count matches). Ensembles: union of their
members' sets (members of one ensemble share their files). Subsampled to at most 1M rows (fixed seed).
Space: the network input, x = ([T, BoxCox(Y)] - x_mu) / x_sd and (log10 dt - mu) / sd (24 dims; scaler of the model,
member 0 for ensembles). Distances: nearest neighbour (k = 1) and the mean over k = 5 (sklearn NearestNeighbors, brute).
Outputs: cells/s4_<model>_<case>_<t>.npz (d1, d5 per cell, aligned with the s3 file) and distance_error.csv: per
model, case, time and bin of d1 (log bins), the cell count, mass weight and mean / median of err_hrr and err_state;
distance_fit.csv: least-squares fit log10(err) = a + b log10(d1) per model, case and time.
  python e0/s4_distance.py [--max 1000000]
"""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from legs import R

OUT = "/home/ubuntu/runs/e0"
SEEDED = ["iter1", "iter2", "iter3", "iter4", "iter6"]
_rows = {}


def nrows(f):
    if f not in _rows:
        d = np.load(f, allow_pickle=True)
        _rows[f] = int((~d["excluded"]).sum()) if "excluded" in d else len(d["T"])
    return _rows[f]


def members(mf):
    s = open(mf).read()
    if s.startswith("chemmanifold_ensemble"):
        return [l.split()[1] for l in s.splitlines() if l.startswith("member ")]
    return [mf]


def recipe(member_file):
    d = os.path.dirname(member_file)
    lab = os.path.relpath(d, R)
    log = f"{R}/logs/{lab.replace('/', '_')}.log"
    seed = int(__import__("json").load(open(f"{d}/moe.json"))["config"]["seed"])
    n_first, n_rest = None, 0
    if os.path.exists(log):
        for line in open(log):
            m = re.match(r"subset: (\d+) pairs from \S+ \+ all (\d+) from the other files", line)
            if m:
                n_first, n_rest = int(m.group(1)), int(m.group(2))
                break
    files = [f"{R}/general/pairs.npz"]
    if n_rest:
        cum = 0
        for it in SEEDED:
            f = f"{R}/{it}/pairs_seeded.npz"
            cum += nrows(f)
            files.append(f)
            if cum == n_rest:
                break
        else:
            raise RuntimeError(f"{lab}: cannot match {n_rest} seeded rows")
    return lab, tuple(files), n_first, seed, log


def training_inputs(rec):
    lab, files, n_first, seed, _ = rec
    T, Y, dt = [], [], []
    for f in files:
        d = np.load(f, allow_pickle=True)
        keep = ~d["excluded"] if "excluded" in d else np.ones(len(d["T"]), bool)
        T.append(d["T"][keep]); Y.append(d["Y"][keep]); dt.append(d["dt"][keep])
    if n_first is not None:
        n0 = len(T[0])
        sel = np.random.default_rng(seed).choice(n0, max(0, min(n0, n_first)), replace=False)
        T[0], Y[0], dt[0] = T[0][sel], Y[0][sel], dt[0][sel]
    return np.concatenate(T), np.concatenate(Y), np.concatenate(dt)


def feats(T, Y, dt, arr):
    x = np.column_stack([T, ((np.maximum(Y, 0) + 1e-10) ** 0.1 - 1) / 0.1])
    xs = (x - arr["x_mu"]) / arr["x_sd"]
    mu, sd = arr["ldt"]
    return np.column_stack([xs, (np.log10(dt) - mu) / sd]).astype(np.float32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=1_000_000)
    a = ap.parse_args()
    from fieldsets import own_sets
    sets = own_sets()
    mfile = {m: mf for m, mf, *_ in sets}
    rows, fits, info = [], [], []
    cache = {}
    for model, mf in sorted(mfile.items()):
        cells = sorted(glob.glob(f"{OUT}/cells/s3_{model.replace('/', '__')}_*.npz"))
        if not cells:
            continue
        mem = members(mf)
        recs = [recipe(m) for m in mem]
        key = tuple(sorted(set((r[1], r[2], r[3]) for r in recs)))
        arr = np.load(mem[0].replace("chemmanifold_model.txt", "moe.npz"))
        if key not in cache:
            parts = [training_inputs(r) for r in {(r[1], r[2], r[3]): r for r in recs}.values()]
            T = np.concatenate([p[0] for p in parts]); Y = np.concatenate([p[1] for p in parts])
            dt = np.concatenate([p[2] for p in parts])
            n_all = len(T)
            if n_all > a.max:
                s = np.random.default_rng(0).choice(n_all, a.max, replace=False)
                T, Y, dt = T[s], Y[s], dt[s]
            cache.clear()
            cache[key] = (T, Y, dt, n_all)
        T, Y, dt, n_all = cache[key]
        X = feats(T, Y, dt, arr)
        nn = NearestNeighbors(n_neighbors=5, algorithm="brute").fit(X)
        info.append({"model": model, "members": len(mem), "train_rows": n_all, "used_rows": len(X),
                     "recipes": "; ".join(f"{r[0]}: {' + '.join(os.path.relpath(f, R) for f in r[1])}"
                                          f" (first-file subset {r[2]}, seed {r[3]})" for r in recs)})
        print(info[-1], flush=True)
        for f in cells:
            c = np.load(f, allow_pickle=True)
            case, t = re.search(r"_([AB])_([0-9.]+)\.npz$", f).groups()
            q = feats(c["T"], c["Y0"].astype(float), c["dt"], arr)
            dist, _ = nn.kneighbors(q)
            d1, d5 = dist[:, 0], dist.mean(1)
            np.savez_compressed(f.replace("/s3_", "/s4_"), idx=c["idx"], d1=d1, d5=d5)
            eh, es, w = c["err_hrr"], c["err_state"], c["w"]
            ok = np.isfinite(eh) & np.isfinite(es)
            edges = np.array([0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, np.inf])
            b = np.digitize(d1, edges) - 1
            for k in range(len(edges) - 1):
                m = ok & (b == k)
                if not m.any():
                    continue
                rows.append({"model": model, "case": case, "time": float(t), "d1_lo": edges[k], "d1_hi": edges[k + 1],
                             "cells": int(m.sum()), "mass_weight": float(w[m].sum()),
                             "d5_mean": float(d5[m].mean()), "err_hrr_mean": float(eh[m].mean()),
                             "err_hrr_median": float(np.median(eh[m])), "err_state_mean": float(es[m].mean()),
                             "err_state_median": float(np.median(es[m]))})
            for name, e in (("err_hrr", eh), ("err_state", es)):
                m = ok & (d1 > 0) & (e > 0)
                if m.sum() > 10:
                    bb, aa = np.polyfit(np.log10(d1[m]), np.log10(e[m]), 1)
                    r = np.corrcoef(np.log10(d1[m]), np.log10(e[m]))[0, 1]
                    fits.append({"model": model, "case": case, "time": float(t), "error": name, "a": aa, "b": bb,
                                 "r": r, "cells": int(m.sum())})
            print(f"  {model} {case} {t}: d1 median {np.median(d1):.3g}, p95 {np.percentile(d1, 95):.3g}", flush=True)
        pd.DataFrame(rows).to_csv(f"{OUT}/distance_error.csv", index=False, float_format="%.5g")
        pd.DataFrame(fits).to_csv(f"{OUT}/distance_fit.csv", index=False, float_format="%.5g")
        pd.DataFrame(info).to_csv(f"{OUT}/distance_training_sets.csv", index=False)


if __name__ == "__main__":
    main()
