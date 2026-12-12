#!/bin/bash
# E8 frozen training recipe (docs/experiments/LOG.md section "E8", pre-registered at bf00c44).
# FROZEN: committed before any E8 training, never edited during E8.
# = configs/e2/recipe_D6_conv.sh (E2f) with ONLY the data set changed:
#   D6 (the same files and --subset as E2f: 0 general pairs + all 2,184,110 iter1-4+6 seeded pairs), then
#   --drop 300000 --drop-seed 0 (300,000 random D6 pairs removed, rng 0), then --add /home/ubuntu/runs/e8/pairs_e8.npz
#   (the 300,000 E8 exploration pairs, scripts/45_e8_explore.py: X1/X2/X3 100,000 each, ARC22 labels, own bench flames
#   of E2 r0..r7 and E2f c0..c3 as STARTING states only). Training-set size = 2,184,110 as D6.
# Everything else identical to E2f: segments (rollout loss), seeds 1000 + i for e_i (paired with E2f c_i), 3 threads,
# 6 experts, dt 1e-6..1e-3, 15 expert / 60 joint epochs, w-rate 1, w-state 0.05 rel, w-hrr 20, w-elem 10, w-nox 0.
# Code: scripts/27_train_moe.py of this branch (the E6 additions --loss-species/--w-relinc are off by default and leave
# the D6 losses unchanged; --drop/--add are the only new data options). Output /home/ubuntu/runs/e8/models/e_i.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e6-wt
OUT=/home/ubuntu/runs/e8/models
NS=2184110
train_e8() { # i  -> trains e_i (seed 1000 + i, paired with E2f c_i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/e$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --drop 300000 --drop-seed 0 --add /home/ubuntu/runs/e8/pairs_e8.npz \
    --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
