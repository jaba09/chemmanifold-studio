#!/bin/bash
# E6b NOx network recipe (docs/experiments/LOG.md section "E6b", pre-registered at d7a839a).
# FROZEN: committed before any E6b training, never edited during E6b.
#
# One factor vs configs/e6/recipe_nox.sh (E6): the NOx loss. Identical: data (D6 pairs: general/pairs.npz first with 0
# pairs drawn + all iter1-4 + iter6 seeded pairs, sha256 configs/e2/recipe_D6.sha256), inputs (full state + dt),
# MoE family and size (6 experts, hidden 128, 3 layers, router 64), schedule (15 expert + 20 joint epochs, no rollout),
# loss species (NO, NO2, N2O, HCN), seeds 2000-2003, 3 threads, nice 10, plug-in noxModel override, BASE, legs, metrics.
# NOx loss (replaces ALL of E6's rate-error terms on the N species: w-rate, w-state, w-nox and the expert-local
# standardised rate term w-local, i.e. every term dominated by flame-front spikes):
#   e = (dY_model - dY_ARC22) / (|dY_ARC22| + eps_s), eps_s = 1e-3 x median |dY_ARC22,s| over the training pairs,
#   Huber(1) on e, mean over the 4 species; pair weights so that each T band 300-450-600-800-1000-1200-1400-1600-1800-
#   2000-2400 K carries equal total weight (pairs below 300 / above 2400 K count in the edge bands) -> --w-relinc 1
#   --relinc-eps 1e-3 --band-balance. Kept (routing aids, not NOx losses): router cross-entropy and balance terms.
# Output /home/ubuntu/runs/e6/models/b_i; ensemble /home/ubuntu/runs/e6/ens/nox_b (blend mean).
# Offline gate (before any leg): held-out hot pairs = T > 1500 K pairs of general/pairs.npz (physics pairs, never drawn
# in training: --subset-from-first draws 0 of them), 50 000 drawn with seed 44: 4-run ensemble (mean rate, the
# plug-in's mean) sum NO increment / ARC22 in 0.8-1.25 and median relative NO error < 0.3 (scripts/44_e6_nox.py gate).
set -euo pipefail
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/e6-wt
OUT=/home/ubuntu/runs/e6/models
NS=2184110
train_nox_b() { # i -> trains b_i
  local i=$1 seed=$((2000 + $1))
  cd $R
  nice -n 10 $P -I $W/scripts/27_train_moe.py $OUT/b$i general/pairs.npz \
    iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz iter6/pairs_seeded.npz \
    --no-rollout --seed $seed --threads 3 --experts 6 --dt-min 1e-6 --dt-max 1e-3 \
    --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 20 \
    --loss-species NO,NO2,N2O,HCN --w-rate 0 --w-state 0 --w-nox 0 --w-local 0 --w-hrr 0 --w-elem 0 \
    --w-relinc 1 --relinc-eps 1e-3 --band-balance
}
