#!/bin/bash
# ANN benchmark stage S3: 4 seeds (1000-1003) per selected family on full D6 (90 % train / 10 % held-out, rng 0),
# selection by the pre-registered S1 rule (docs/experiments/LOG.md "ANNBENCH"). Same losses as S1.
# usage: bash configs/annbench/s3.sh JOBS THREADS FAMILY [FAMILY ...]   (family names as in s1.sh: mlp, mlp_state,
#        resfilm, kan, ... or moe; a "FAM:FORM" token trains FAM with that output form, e.g. kan:state)
# Epoch cap 30, wall cap 7 h per member (= E2f member time). Ensembles (blend mean of the 4 members) are scored at the end.
set -euo pipefail
JOBS=$1; TH=$2; shift 2
R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
W=/home/ubuntu/annbench-wt
O=/home/ubuntu/runs/annbench/s3
mkdir -p $O/models
if [ ! -f $O/split/train.npz ]; then
  $P -I $W/scripts/50_annbench_split.py $O/split $R/iter1/pairs_seeded.npz $R/iter2/pairs_seeded.npz \
    $R/iter3/pairs_seeded.npz $R/iter4/pairs_seeded.npz $R/iter6/pairs_seeded.npz --n 0 --seed 0
fi
job() {  # token seed
  local tok=$1 s=$2 name=${1/:/_} d
  d=$O/models/${name}_s$s
  [ -f $d/DONE ] && return 0
  mkdir -p $d
  export OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH
  if [ "$tok" = moe ]; then
    (cd $R && nice -n 19 $P -I $W/scripts/27_train_moe.py $d $O/split/train.npz --segments general/segments.npz \
      --seed $s --threads $TH --experts 6 --dt-min 1e-6 --dt-max 1e-3 --epochs-expert 15 --epochs-joint 60 \
      --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0) > $d/stdout.log 2>&1 || return 1
  else
    local f=${tok%%:*} form=""
    case $tok in *:*) form="--form ${tok#*:}";; esac
    case $f in mlp_dy) f=mlp; form="--form dy";; mlp_state) f=mlp; form="--form state";; esac
    (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $O/split/train.npz --family $f $form --seed $s \
      --threads $TH --epochs 30 --time-cap-h 7 --segments general/segments.npz) > $d/stdout.log 2>&1 || return 1
  fi
  touch $d/DONE
}
export -f job; export R P W O TH
for f in "$@"; do for s in 1000 1001 1002 1003; do echo "$f $s"; done; done \
  | xargs -P $JOBS -L1 bash -c 'job $0 $1 || echo "FAILED $0 $1" >> $O/failed.txt'
ENS=()
for f in "$@"; do
  n=${f/:/_}; m=$(ls -d $O/models/${n}_s*/DONE 2>/dev/null | xargs -rn1 dirname | paste -sd,)
  [ -n "$m" ] && ENS+=("ens_$n=$m")
done
M=$(ls -d $O/models/*/DONE | xargs -n1 dirname | tr "\n" " ")
nice -n 19 $P -I $W/scripts/52_annbench_score.py $O/split/heldout.npz --models $M --ens "${ENS[@]}" --g0 \
  --out $O/scores_s3.csv > $O/score.log 2>&1
echo "S3 done $(date)" >> $O/progress.txt
