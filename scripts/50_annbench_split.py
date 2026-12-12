#!/usr/bin/env python3
"""ANN benchmark: fixed train / held-out split of the D6 pairs (physics exploration only).

  python scripts/50_annbench_split.py OUTDIR PAIRS.npz [PAIRS.npz ...] [--n 400000] [--heldout 0.1] [--seed 0]
Writes OUTDIR/train.npz and OUTDIR/heldout.npz (keys T, Y, dt, dY, species), the same files for every family.
--n 0 keeps every pair (full-D6 stage); the held-out share is then taken from all pairs.
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from chemmanifold.annbench import load_pairs

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("pairs", nargs="+")
ap.add_argument("--n", type=int, default=400000)
ap.add_argument("--heldout", type=float, default=0.1)
ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
D = load_pairs(a.pairs)
N = len(D["T"])
rng = np.random.default_rng(a.seed)
sel = rng.permutation(N)[: (a.n if 0 < a.n < N else N)]
nh = int(a.heldout * len(sel))
os.makedirs(a.out, exist_ok=True)
for name, idx in (("heldout", np.sort(sel[:nh])), ("train", np.sort(sel[nh:]))):
    np.savez(os.path.join(a.out, f"{name}.npz"), species=np.array(D["species"]),
             **{k: D[k][idx] for k in ("T", "Y", "dt", "dY")})
    print(f"{name}: {len(idx)} pairs")
json.dump({"sources": a.pairs, "n_total": int(N), "n": int(len(sel)), "heldout": nh, "seed": a.seed},
          open(os.path.join(a.out, "split.json"), "w"), indent=1)
