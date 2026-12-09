#!/bin/bash
# E2 frozen training recipe (docs/experiments/LOG.md section "E2", pre-registered at commit fee72da).
# FROZEN: committed before any E2 training, never edited during E2.
#
# Source of the recipe: COVLOOP ablation 7 "D6" (results/covloop/ablation7.md, branch claude/project-thread-ncje37,
# commit 6a679df) = the iter6 "nox0" models, trained by train() in /home/ubuntu/runs/covloop/run_iter6_25.sh:
#   27_train_moe.py iter6/$1 general/pairs.npz iter1..iter4/pairs_seeded.npz iter6/pairs_seeded.npz
#     --segments general/segments.npz --seed $2 --threads 4 --experts 6 --dt-min 1e-6 --dt-max 1e-3 --subset $NS
#     --subset-from-first --epochs-expert 15 --epochs-joint 20 --w-rate 1 --w-state 0.05 --state-mode rel
#     --w-hrr 20 --w-elem 10            (--w-nox not passed: default 0.0, confirmed in iter6/nox0_s0/moe.json)
# NS = 2184110 = all seeded pairs (iter1-4 + iter6), so 0 general pairs are drawn ("seeded-only").
# The seed only changes the network init / batch order here (the subset draw takes 0 pairs).
#
# E2 differences from that command, none of them part of the recipe:
#   * --w-nox 0 is written explicitly (same value as the default);
#   * seed r_i = 1000 + i (i = 0..7), so no E2 run repeats a D6 seed (0-3);
#   * --threads 3 (D6 used 4, ablation7 D3/D4 used 2): CPU cap of 4 threads on sim1 beside Javier's phase8 job
#     (3 for training + 1 for the bench of the previous model);
#   * output dir /home/ubuntu/runs/e2/models/r_i; run at nice 10.
#
# Data: /home/ubuntu/runs/covloop/{general/pairs.npz (0 pairs drawn), general/segments.npz (rollout segments),
#   iter1,iter2,iter3,iter4,iter6/pairs_seeded.npz}; full sha256 in configs/e2/recipe_D6.sha256 (checked 2026-12-09).
# Code: scripts/27_train_moe.py of this branch (identical to covloop-wt 6a679df; last change 2639474).
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e0-wt
OUT=/home/ubuntu/runs/e2/models
NS=2184110
train_e2() { # i  -> trains r_i
  local i=$1 seed=$((1000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/r$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --segments general/segments.npz --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 20 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0
}
# Ensembles: plug-in "blend mean" over member chemmanifold_model.txt files (same header as ablation7 mkens),
# default "abundance" projection. Bench: openfoam/bench1d/run_bench.sh NAME --mode premixed --phi 1.0 --model DIR
# (COVLOOP numerics maxDeltaT 1e-5, maxCo 0.4; reference ARC22 S_L 0.356314 m/s at the same numerics).
# Case B 2 ms leg: openfoam/e2/run_leg_e2.sh (= covloop tools/run_leg.sh, endTime 0.052, writeInterval 1e-4, but 4 MPI
# ranks, simple (4 1 1)), scored by /home/ubuntu/runs/covloop/tools/leg_gate.py; E2 fail = max front shift > 1 mm or
# HRR ratio at 2 ms < 0.5 (E1-a convention; leg_gate's own PASS/FAIL uses 0.8-1.25 and is logged too).
