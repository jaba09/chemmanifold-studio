#!/bin/bash
# ANN benchmark stage S1 (screen), frozen before any S1 training (docs/experiments/LOG.md "ANNBENCH").
# usage: bash configs/annbench/s1.sh JOBS        (JOBS = parallel 2-thread trainings; all at nice 19 so E8 and
#        Javier's jobs keep priority and S1 only takes idle cores)
# Data: D6 = iter1-4 + iter6 pairs_seeded.npz (2,184,110 ARC22 pairs, physics exploration only), fixed split
#   400,000 pairs (rng 0) -> 360,000 train / 40,000 held-out; rollout segments general/segments.npz.
# Every family: seed 1000, 2 threads, up to 30 epochs, early stop on a 5 % validation share of train, 3 h cap,
#   D6 loss weights (w_rate 1, w_state 0.05 rel, w_hrr 20, w_elem 10, rollout 0.1).
# MoE reference: scripts/27 with the E2 D6 recipe flags (15 expert + 20 joint epochs) on the same train.npz.
set -euo pipefail
JOBS=${1:-4}
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/annbench-wt
O=/home/ubuntu/runs/annbench/s1
mkdir -p $O/models
if [ ! -f $O/split/train.npz ]; then
  $P -I $W/scripts/50_annbench_split.py $O/split $R/iter1/pairs_seeded.npz $R/iter2/pairs_seeded.npz \
    $R/iter3/pairs_seeded.npz $R/iter4/pairs_seeded.npz $R/iter6/pairs_seeded.npz --n 400000 --seed 0
fi
job() {
  local f=$1 d=$O/models/$1
  export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
  [ -f $d/DONE ] && return 0
  mkdir -p $d
  if [ "$f" = moe ]; then
    (cd $R && nice -n 19 $P -I $W/scripts/27_train_moe.py $d $O/split/train.npz --segments general/segments.npz \
      --seed 1000 --threads 2 --experts 6 --dt-min 1e-6 --dt-max 1e-3 --epochs-expert 15 --epochs-joint 20 \
      --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0) > $d/stdout.log 2>&1 || return 1
  else
    local form=""; case $f in mlp_dy) form="--form dy"; f=mlp;; mlp_state) form="--form state"; f=mlp;; esac
    (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $O/split/train.npz --family $f $form --seed 1000 \
      --threads 2 --epochs 30 --time-cap-h 3 --segments general/segments.npz) > $d/stdout.log 2>&1 || return 1
  fi
  touch $d/DONE
}
export -f job; export R P W O
# slowest first so the queue ends together
printf "%s\n" transformer node latent moe deeponet resfilm pgmoe kan mlp fourier hetero wide mlp_dy mlp_state gbt \
  | xargs -P $JOBS -I{} bash -c 'job {} || echo "FAILED {}" >> $O/failed.txt'
M=$(ls -d $O/models/*/DONE | xargs -n1 dirname | tr "\n" " ")
nice -n 19 $P -I $W/scripts/52_annbench_score.py $O/split/heldout.npz --models $M --g0 --out $O/scores_s1.csv \
  > $O/score.log 2>&1
echo "S1 done $(date)" >> $O/progress.txt
