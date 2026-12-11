#!/bin/bash
# E6 NOx network recipe (docs/experiments/LOG.md section "E6", pre-registered at 66d3517).
# FROZEN: committed before any E6 training, never edited during E6.
#
# Data: exactly the D6 physics pairs of configs/e2/recipe_D6.sh (general/pairs.npz first with 0 pairs drawn, then ALL
#   iter1-4 + iter6 seeded pairs; ARC22 labels; no CFD data: 27_train_moe.py refuses CFD/DI/shadow origins);
#   sha256 in configs/e2/recipe_D6.sha256.
# Inputs: full state (T, 22 Y) + dt, the same MoE features and family as D6 (top-2 MoE, 6 experts, expert hidden 128,
#   3 layers, router 64; same partition and stage schedule: 15 expert epochs, 20 joint epochs).
# Outputs used: only the increments of the N species except N2 (NO, NO2, N2O, HCN; the plug-in's noxModel override,
#   N2 closes the N balance). Losses only on those 4 species (--loss-species), each scaled per species:
#   * w-rate 1: rate error in per-species standardised units (rate / per-species std of the rate = increment/dt);
#   * w-state 1, state-mode rel: Box-Cox state error per sample and species / (|Box-Cox increment| + 0.01 RMS of that
#     species), Huber (the --w-state term of D6, with weight 1 instead of 0.05 since there is no HRR/element term here);
#   * w-nox 1: one-step NO + NO2 (NO-equivalent) rate in pairs with T > 1500 K, relative to |ref| + 0.05 RMS, Huber.
#   Off: rollout (closed-loop full-state segments), HRR and element losses (they act on the non-N outputs, which the
#   override does not use). The non-N outputs are untrained.
# Seeds 2000-2003 (no E2/D6 seed reused); 3 threads per run, nice 10; output /home/ubuntu/runs/e6/models/n_i.
# NOx ensemble = `blend mean` of n0..n3 (plug-in noxModel, cme_nox_apply: mean rate of the members).
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e6-wt
OUT=/home/ubuntu/runs/e6/models
NS=2184110
train_nox() { # i -> trains n_i
  local i=$1 seed=$((2000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/n$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --no-rollout --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 20 \
    --loss-species NO,NO2,N2O,HCN --w-rate 1 --w-state 1 --state-mode rel --w-nox 1 --w-hrr 0 --w-elem 0
}
