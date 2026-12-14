#!/bin/bash
# E10 frozen training recipe (docs/experiments/LOG.md section "E10", pre-registered at 798d252).
# FROZEN: committed before any E10 training, never edited during E10.
# = configs/e2/recipe_D6_conv.sh (E2f) with ONLY the data set changed (same construction as configs/e8/recipe.sh):
#   D6 (the same files and --subset as E2f: 0 general pairs + all 2,184,110 iter1-4+6 seeded pairs), then
#   --drop 300000 --drop-seed 0 (300,000 random D6 pairs removed, rng 0), then --add /home/ubuntu/runs/e10/pairs_e10.npz
#   (the 300,000 E10 exploration pairs, scripts/48_e10_explore.py: X1 150,000, X3 75,000, X4 75,000, ARC22 labels,
#   ARC22 Case A control (FIXWALL) cells at 0.3025-0.325 s as STARTING states only). Training-set size = 2,184,110.
# Everything else identical to E2f: segments (rollout loss), seeds 1000 + i for a_i (paired with E2f c_i), 3 threads,
# 6 experts, dt 1e-6..1e-3, 15 expert / 60 joint epochs, w-rate 1, w-state 0.05 rel, w-hrr 20, w-elem 10, w-nox 0.
# Code: scripts/27_train_moe.py of this branch (as E8). Output /home/ubuntu/runs/e10/models/a_i.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e6-wt
OUT=/home/ubuntu/runs/e10/models
NS=2184110
train_e10() { # i  -> trains a_i (seed 1000 + i, paired with E2f c_i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/a$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --drop 300000 --drop-seed 0 --add /home/ubuntu/runs/e10/pairs_e10.npz \
    --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
