#!/bin/bash
# E2g frozen training recipe (docs/experiments/LOG.md section "E2g drift-direction exploration").
# FROZEN: committed before any E2g training, never edited during E2g.
# = configs/e2/recipe_D6_conv.sh (E2f: D6 with --epochs-joint 60) with ONE change: the physics drift-direction pairs
# /home/ubuntu/runs/e2g/pairs_drift.npz (scripts/45_drift_sampling.py) appended to the seeded pairs, and NS = all
# seeded + drift pairs (so still 0 general pairs are drawn). Seeds 1000 + i for g_i (i = 0..3). Output /home/ubuntu/runs/e2g/models/g_i.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e0-wt
OUT=/home/ubuntu/runs/e2g/models
DRIFT=/home/ubuntu/runs/e2g/pairs_drift.npz
train_e2g() { # i  -> trains g_i (seed 1000 + i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  local NS=$($P -c "import numpy as np; print(sum(len(np.load(f)['T']) for f in ['iter1/pairs_seeded.npz','iter2/pairs_seeded.npz','iter3/pairs_seeded.npz','iter4/pairs_seeded.npz','iter6/pairs_seeded.npz','$DRIFT']))")
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/g$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz $DRIFT \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
