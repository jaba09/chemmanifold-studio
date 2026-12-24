#!/usr/bin/env python3
"""ANN benchmark: train one model of one family on physics pairs (same losses as the frozen D6 recipe).

  python scripts/51_annbench_train.py OUT TRAIN.npz --family mlp [--form rate|dy|state] [--seed 1000]
         [--threads 2] [--epochs 30] [--time-cap-h 3] [--segments general/segments.npz] [--smoke]
  python scripts/51_annbench_train.py OUT TRAIN.npz --family gbt        (non-ANN floor, offline only)
Families: chemmanifold.annbench.FAMILIES. The MoE reference is trained with scripts/27_train_moe.py.
"""
import argparse, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from chemmanifold import annbench as ab
from chemmanifold.moe import RolloutThermo
from chemmanifold.general_sampling import SKEL

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("pairs", nargs="+")
ap.add_argument("--family", required=True, choices=ab.FAMILIES + ["gbt"])
ap.add_argument("--form", default="", choices=["", "rate", "dy", "state", "xstate"])
ap.add_argument("--seed", type=int, default=1000)
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--epochs", type=int, default=30)
ap.add_argument("--time-cap-h", type=float, default=3.0)
ap.add_argument("--lr", type=float)
ap.add_argument("--batch", type=int)
ap.add_argument("--segments", nargs="*", default=[])
ap.add_argument("--no-rollout", action="store_true")
ap.add_argument("--mech", default=SKEL)
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--elem-head", action="store_true", help="exact element conservation built into the output")
ap.add_argument("--width", type=float, default=1.0, help="S10: hidden-width multiplier (1 = S3 sizes)")
ap.add_argument("--plateau-epochs", type=int, default=0, help="S10: early stop window (0 = off)")
ap.add_argument("--plateau-tol", type=float, default=0.005)
ap.add_argument("--div-guard", action="store_true", help="S10 amendment: reload best + halve lr on divergence")
ap.add_argument("--w-nox", type=float, default=0.0, help="ANNBENCH S7b: one-step NOx loss weight (0 = off)")
ap.add_argument("--nox-tmin", type=float, default=1500.0)
ap.add_argument("--nox-eps", type=float, default=0.05)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
D = ab.load_pairs(a.pairs)
logf = open(os.path.join(a.out, "train.log"), "w")
def log(s):
    s = time.strftime("%H:%M:%S ") + s
    print(s, flush=True); logf.write(s + "\n"); logf.flush()
if a.family == "gbt":
    import torch; torch.set_num_threads(a.threads)
    os.environ["OMP_NUM_THREADS"] = str(a.threads)
    t0 = time.time()
    g = ab.GBTFloor().fit(D["T"], D["Y"], D["dt"], D["dY"], D["species"], seed=a.seed,
                          max_iter=20 if a.smoke else 300, log=log)
    g.save(a.out)
    log(f"gbt trained in {time.time() - t0:.0f} s")
    sys.exit()
cfg = ab.BenchConfig(family=a.family, form=a.form, seed=a.seed, threads=a.threads, epochs=a.epochs,
                     time_cap_h=a.time_cap_h, smoke=a.smoke, elem_head=a.elem_head, species=D["species"],
                     w_nox=a.w_nox, nox_tmin=a.nox_tmin, nox_eps=a.nox_eps, width=a.width,
                     plateau_epochs=a.plateau_epochs, plateau_tol=a.plateau_tol,
                     div_guard=a.div_guard)
if a.lr: cfg.lr = a.lr
if a.batch: cfg.batch = a.batch
seg = None
if a.segments and not a.no_rollout:
    parts = [np.load(p, allow_pickle=True) for p in a.segments]
    seg = {k: np.concatenate([d[k] for d in parts]) for k in ("T0", "Y0", "dt", "Tref", "Yref")}
th = RolloutThermo(D["species"], a.mech)
m = ab.BenchSurrogate(cfg).fit(D["T"], D["Y"], D["dt"], D["dY"], segments=seg, thermo=th, log=log)
m.save(a.out)
log(f"saved {a.out}")
