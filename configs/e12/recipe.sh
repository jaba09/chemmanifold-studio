#!/bin/bash
# E12 frozen training recipe (docs/experiments/LOG.md section "E12 stronger chained-step (rollout) training").
# FROZEN: committed before any E12 training, never edited during E12.
# = configs/e2/recipe_D6_conv.sh (E2f) with ONE factor changed: the closed-loop rollout loss strength.
#   E2f: --w-rollout default 0.1, --rollout-every default 25 (one 32-segment x 24-step rollout batch every 25 joint batches)
#   E12: --w-rollout 1.0, --rollout-every $RE, RE = 5 (default) or 10, fixed by the pre-registered timing smoke before
#        the four runs start (RE = 10 if one joint epoch at RE = 5 costs more than 3x an E2f joint epoch).
# Same data (D6), same segments (general/segments.npz), same seeds 1000 + i for d_i (paired with E2f c_i), threads 3,
# nice 10; output /home/ubuntu/runs/e12/models/d_i.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e0-wt
OUT=/home/ubuntu/runs/e12/models
NS=2184110
RE=${RE:-5}
train_e12() { # i  -> trains d_i (seed 1000 + i, same seeds as E2f c_i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/d$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0 \
    --w-rollout 1.0 --rollout-every $RE
}
