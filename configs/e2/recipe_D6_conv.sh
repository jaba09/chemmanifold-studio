#!/bin/bash
# E2f frozen training recipe (docs/experiments/LOG.md section "E2f converged joint training").
# FROZEN: committed before any E2f training, never edited during E2f.
# = configs/e2/recipe_D6.sh (E2, commit bb78bc4) with ONE field changed: --epochs-joint 20 -> 60 (the cosine schedule
# of the joint stage scales with it). Seeds 1000 + i for c_i, i = 0..3 (the seeds of E2 r0..r3: paired comparison).
# Same data, threads 3, nice 10; output /home/ubuntu/runs/e2f/models/c_i.
# The rest of the recipe and its provenance: see the header of configs/e2/recipe_D6.sh.
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e0-wt
OUT=/home/ubuntu/runs/e2f/models
NS=2184110
train_e2f() { # i  -> trains c_i (seed 1000 + i, same seeds as E2 r_i)
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/c$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 60 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
# Ensembles: plug-in "blend mean" over member chemmanifold_model.txt files (same header as ablation7 mkens),
# default "abundance" projection. Bench: openfoam/bench1d/run_bench.sh NAME --mode premixed --phi 1.0 --model DIR
# (COVLOOP numerics maxDeltaT 1e-5, maxCo 0.4; reference ARC22 S_L 0.356314 m/s at the same numerics).
# Case B 2 ms leg: openfoam/e2/run_leg_e2.sh (= covloop tools/run_leg.sh, endTime 0.052, writeInterval 1e-4, but 4 MPI
# ranks, simple (4 1 1)), scored by /home/ubuntu/runs/covloop/tools/leg_gate.py; E2 fail = max front shift > 1 mm or
# HRR ratio at 2 ms < 0.5 (E1-a convention; leg_gate's own PASS/FAIL uses 0.8-1.25 and is logged too).
