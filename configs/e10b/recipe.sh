#!/bin/bash
# E10b frozen training recipe (docs/experiments/LOG.md section "E10b", pre-registered at 31c5c9e).
# FROZEN: committed before any E10b training, never edited during E10b.
# = configs/e10/recipe.sh with ONLY one change: no --drop. Training set = full D6 (the same files and --subset as E2f:
#   0 general pairs + all 2,184,110 iter1-4+6 seeded pairs) + --add /home/ubuntu/runs/e10/pairs_e10.npz (the unchanged
#   300,000 E10 exploration pairs) = 2,484,110 pairs. Same epochs as E2f/E10 (about 14 % more optimiser steps).
# Everything else identical to E2f/E10: segments (rollout loss), seeds 1000 + i for b_i (paired with E2f c_i and
# E10 a_i), 3 threads, 6 experts, dt 1e-6..1e-3, 15 expert / 60 joint epochs, w-rate 1, w-state 0.05 rel, w-hrr 20,
# w-elem 10, w-nox 0. Code: scripts/27_train_moe.py of this branch. Output /home/ubuntu/runs/e10b/models/b_i.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e6-wt
OUT=/home/ubuntu/runs/e10b/models
NS=2184110
train_e10b() { # i  -> trains b_i (seed 1000 + i, paired with E2f c_i and E10 a_i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/b$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --add /home/ubuntu/runs/e10/pairs_e10.npz \
    --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
