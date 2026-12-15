#!/bin/bash
# ANN benchmark stage S6 = element head (EH): the S3 latent-ODE and ResNet-FiLM recipes, identical except that the
# network output is projected onto the element-conserving subspace inside the network (--elem-head, training and
# inference), so no element correction is needed after the step. Pre-registered in docs/experiments/LOG.md
# "ANNBENCH S6" before any run. Same split as S3 (/home/ubuntu/runs/annbench/s3/split), seeds 1000-1003.
# usage: setsid nohup bash configs/annbench/s6.sh JOBS THREADS > /home/ubuntu/runs/annbench/s6/driver.out 2>&1 &
# Library: /home/ubuntu/runs/annbench/lib3 (C core with bench.elem_P; build as openfoam/annbench/README.md, -arc).
set -u
JOBS=${1:-8}; TH=${2:-2}
O=/home/ubuntu/runs/annbench; S3=$O/s3; E=$O/s6; W=${W:-/home/ubuntu/annbench-eh-wt}; R=/home/ubuntu/runs/covloop
T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
mkdir -p $E/models $E/ens $E/bench $E/logs $O/legs
LOG=$E/walltime.log; PROG=$E/progress.tsv
echo "S6 start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
# 1) training (as s3.sh, + --elem-head)
job() {  # family seed
  local d=$E/models/$1_eh_s$2
  [ -f $d/DONE ] && return 0
  mkdir -p $d
  export OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH
  (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $S3/split/train.npz --family $1 --seed $2 \
    --threads $TH --epochs 30 --time-cap-h 7 --segments general/segments.npz --elem-head) > $d/stdout.log 2>&1 || return 1
  touch $d/DONE
}
export -f job; export R P W E S3 TH
for f in latent resfilm; do for s in 1000 1001 1002 1003; do echo "$f $s"; done; done \
  | xargs -P $JOBS -L1 bash -c 'job $0 $1 || echo "FAILED $0 $1" >> $E/failed.txt'
echo -e "train\tdone\t$(date -Is)" >> $PROG
# 2) offline scores (same scorer and test pairs as S3; 0D ignition test included as in S3)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ ! -f $E/scores_s6.csv ]; then
  M=$(ls -d $E/models/*/DONE | xargs -n1 dirname | tr "\n" " ")
  ENS=()
  for f in latent resfilm; do ENS+=("ens_${f}_eh=$(ls -d $E/models/${f}_eh_s*/DONE | xargs -n1 dirname | paste -sd,)"); done
  nice -n 19 $P -I $W/scripts/52_annbench_score.py $S3/split/heldout.npz --models $M --ens "${ENS[@]}" --g0 \
    --out $E/scores_s6.csv > $E/score.log 2>&1
  echo -e "score\tdone\t$(date -Is)" >> $PROG
fi
# 3) C export (parity vs PyTorch checked by scripts/53) and ensembles
for f in latent resfilm; do for s in 1000 1001 1002 1003; do
  d=$E/models/${f}_eh_s$s
  [ -f $d/chemmanifold_tests.txt ] || $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
    || { echo "EXPORT FAILED $d" >> $LOG; exit 1; }
done; done
mkens() { # name family
  local d=$E/ens/$1; mkdir -p $d; [ -f $d/chemmanifold_model.txt ] && return 0
  cp $E/models/$2_eh_s1000/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# ANNBENCH S6 ensemble $1 (mean of $2 element-head seeds 1000-1003)"
    echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4"
    for s in 1000 1001 1002 1003; do echo "member $E/models/$2_eh_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done
  } > $d/chemmanifold_model.txt; }
mkens ens_latent_eh latent; mkens ens_resfilm_eh resfilm
# 4) CFD: 2 ms Case B leg + 1D bench (premixed phi 0.7/1.0/1.3, mixing layer), as s4.sh, library lib3
export BENCH_ROOT=$E/bench CHEMLIB=$O/lib3
leg() { # cores name model_dir
  local C=caseB_ab_$2_2ms; [ -f $O/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $O/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/annbench/run_leg_ab.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $O/legs/$C > $O/legs/$C/gate.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $O/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $W/openfoam/annbench/cleanleg_ab.sh $C >> $LOG 2>&1 || true; }
bench() { # cores name model_dir tag args...
  local c=$1 n=$2 m=$3 t=$4; shift 4
  [ -f $E/bench/${n}_$t/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $c bash $W/openfoam/bench1d/run_bench.sh ${n}_$t "$@" --model $m > $E/bench/${n}_$t.out 2>&1
  echo -e "bench\t$n\t$t\t$(cat $E/bench/${n}_$t/summary.json 2>/dev/null | tr -d '\n' | cut -c1-300)\t$(date -Is)" >> $PROG; }
post() { # cores name
  local m=$E/ens/$2
  bench $1 $2 $m p10 --mode premixed --phi 1.0 & bench $1 $2 $m p07 --mode premixed --phi 0.7 &
  bench $1 $2 $m p13 --mode premixed --phi 1.3 & bench $1 $2 $m mix --mode mixlayer & wait
  leg $1 $2 $m; }
post 0-3 ens_latent_eh & post 4-7 ens_resfilm_eh & wait
echo "S6 done $(date -Is)" >> $LOG
