#!/bin/bash
# ANNBENCH S10 (LOG "ANNBENCH S10", 18e7dde): sweep -> selection (committed) -> converged training -> scores, export ->
# flow gate (bench + Case B 2 ms) for every converged ensemble except node (node only if offline top 3, decided by hand
# after the scores). Long legs for the top 2-3 by flow rank are launched separately. Resumable: every unit skips itself
# when its DONE / output exists. Waits until the other thread's E12 driver has exited (its cpuguard yields cores).
# usage: setsid nohup bash configs/annbench/s10.sh JOBS THREADS > /home/ubuntu/runs/annbench/s10/driver.out 2>&1 &
set -u
JOBS=${1:-8}; TH=${2:-2}
O=/home/ubuntu/runs/annbench; E=$O/s10; S3=$O/s3; W=${W:-/home/ubuntu/annbench-eh-wt}; R=/home/ubuntu/runs/covloop
T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
mkdir -p $E/sweep $E/models $E/ens $E/bench $E/logs $O/legs
LOG=$E/walltime.log; PROG=$E/progress.tsv
echo "S10 driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
if [ -z "${NOWAIT:-}" ]; then
  while [ -f /home/ubuntu/runs/e12/driver.pid ] && kill -0 "$(cat /home/ubuntu/runs/e12/driver.pid)" 2>/dev/null; do sleep 300; done
fi
echo "S10 start (E12 driver gone or NOWAIT) $(date -Is)" >> $LOG
export R P W E S3 TH CHOSEN
# 1) sweep: 5 families x lr {3e-4,1e-3,3e-3} x width {1,2}, seed 1000, 20 epochs
sjob() { # fam lr width
  local d=$E/sweep/$1_lr$2_w$3; [ -f $d/DONE ] && return 0; mkdir -p $d
  export OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH
  (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $S3/split/train.npz --family $1 --seed 1000 \
    --threads $TH --epochs 20 --time-cap-h 20 --segments general/segments.npz --lr $2 --width $3) > $d/stdout.log 2>&1 || return 1
  touch $d/DONE; }
export -f sjob
if [ ! -f $E/sweep/chosen.json ]; then
  for f in node latent deeponet hetero resfilm; do for w in 2 1; do for lr in 3e-4 1e-3 3e-3; do echo "$f $lr $w"; done; done; done \
    | xargs -P $JOBS -L1 bash -c 'sjob $0 $1 $2 || echo "FAILED sweep $0 $1 $2" >> $E/failed.txt'
  echo -e "sweep\tdone\t$(date -Is)" >> $PROG
  $P -I $W/scripts/56_s10_select.py $E/sweep $E/sweep/chosen.json > $E/sweep/select.txt 2>&1 || { echo "SELECT FAILED" >> $LOG; exit 1; }
  (cd $W && mkdir -p results/annbench/s10 && cp $E/sweep/chosen.json $E/sweep/select.txt results/annbench/s10/ \
    && git add -f results/annbench/s10/chosen.json results/annbench/s10/select.txt \
    && git commit -q -m "ANNBENCH S10 sweep: chosen configurations (frozen before the converged training)" \
    && for i in 1 2 3 4; do git fetch -q origin claude/project-thread-3dfdd4 && git merge --no-edit -q FETCH_HEAD; \
       git push -q origin HEAD:claude/project-thread-3dfdd4 && break; sleep 30; done) >> $LOG 2>&1
  echo "sweep selection committed $(cd $W; git rev-parse --short HEAD) $(date -Is)" >> $LOG
fi
# 2) converged training: chosen config x seeds 1000-1003, 75 epochs cap, plateau 10 / 0.5 %, 20 h cap
cjob() { # fam seed
  local d=$E/models/$1_s$2; [ -f $d/DONE ] && return 0; mkdir -p $d
  local base=${1%_eh} eh=""; [ "$base" != "$1" ] && eh="--elem-head"
  local lr w; read lr w < <($P -c "import json;c=json.load(open('$E/sweep/${CHOSEN:-chosen.json}'))['chosen']['$1'];print(c['lr'],c['width'])")
  export OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH
  (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $S3/split/train.npz --family $base --seed $2 \
    --threads $TH --epochs 75 --plateau-epochs 10 --plateau-tol 0.005 --time-cap-h 20 --segments general/segments.npz \
    --lr $lr --width $w --div-guard $eh) > $d/stdout.log 2>&1 || return 1
  touch $d/DONE; }
export -f cjob
for f in node latent latent_eh deeponet hetero resfilm resfilm_eh; do for s in 1000 1001 1002 1003; do echo "$f $s"; done; done \
  | xargs -P $JOBS -L1 bash -c 'cjob $0 $1 || echo "FAILED conv $0 $1" >> $E/failed.txt'
echo -e "train\tdone\t$(date -Is)" >> $PROG
# 3) scores (S3 metrics + 0D ignition + cost) and C export
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FAMS="latent resfilm node deeponet hetero latent_eh resfilm_eh"
if [ ! -f $E/scores_s10.csv ]; then
  M=$(ls -d $E/models/*/DONE | xargs -n1 dirname | tr "\n" " ")
  ENS=(); for f in $FAMS; do ENS+=("ens_${f}=$(ls -d $E/models/${f}_s*/DONE | xargs -n1 dirname | paste -sd,)"); done
  nice -n 19 $P -I $W/scripts/52_annbench_score.py $S3/split/heldout.npz --models $M --ens "${ENS[@]}" --g0 \
    --out $E/scores_s10.csv > $E/score.log 2>&1
  echo -e "score\tdone\t$(date -Is)" >> $PROG
fi
for f in latent resfilm deeponet hetero latent_eh resfilm_eh; do for s in 1000 1001 1002 1003; do
  d=$E/models/${f}_s$s
  [ -f $d/chemmanifold_tests.txt ] || nice -n 19 $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
    || { echo "EXPORT FAILED $d" >> $LOG; echo "EXPORT $d" >> $E/failed.txt; }
done; done
mkens() { # family
  local d=$E/ens/ens_$1; mkdir -p $d; [ -f $d/chemmanifold_model.txt ] && return 0
  cp $E/models/$1_s1000/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# ANNBENCH S10 converged ensemble ens_$1 (mean of seeds 1000-1003)"
    echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4"
    for s in 1000 1001 1002 1003; do echo "member $E/models/$1_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done
  } > $d/chemmanifold_model.txt; }
# 4) flow gate: bench (4 cases) + Case B 2 ms per ensemble, 4 ensembles at a time on 4-core blocks, lib3
export BENCH_ROOT=$E/bench CHEMLIB=$O/lib3
diskok() { while [ "$(df --output=avail -BG /home | tail -1 | tr -dc 0-9)" -lt 5 ]; do echo "disk < 5 GB $(date -Is)" >> $LOG; sleep 600; done; }
bench() { local c=$1 n=$2 m=$3 t=$4; shift 4
  [ -f $E/bench/${n}_$t/summary.json ] && return 0; diskok
  taskset -c $c bash $W/openfoam/bench1d/run_bench.sh ${n}_$t "$@" --model $m > $E/bench/${n}_$t.out 2>&1
  echo -e "bench\t$n\t$t\t$(cat $E/bench/${n}_$t/summary.json 2>/dev/null | tr -d '\n' | cut -c1-300)\t$(date -Is)" >> $PROG; }
leg() { local C=caseB_ab_$2_s10_2ms; [ -f $O/legs/$C/gate.txt ] && return 0; diskok
  grep -q "^end" $O/legs/$C/log.walltime 2>/dev/null || taskset -c $1 bash $W/openfoam/annbench/run_leg_ab.sh $3 $C > $E/logs/$C.runleg 2>&1
  taskset -c $1 $P -I $T/leg_gate.py $O/legs/$C > $O/legs/$C/gate.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $O/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $W/openfoam/annbench/cleanleg_ab.sh $C >> $LOG 2>&1 || true; }
post() { local c=$1 n=ens_$2; [ -f $E/models/$2_s1003/chemmanifold_tests.txt ] || return 0; mkens $2; local m=$E/ens/$n
  bench $c $n $m p10 --mode premixed --phi 1.0 & bench $c $n $m p07 --mode premixed --phi 0.7 &
  bench $c $n $m p13 --mode premixed --phi 1.3 & bench $c $n $m mix --mode mixlayer & wait
  leg $c $n $m; }
( post 0-3 latent; post 0-3 hetero ) & ( post 4-7 resfilm; post 4-7 deeponet ) & ( post 8-11 latent_eh ) & ( post 12-15 resfilm_eh ) & wait
echo "S10 gate done $(date -Is)" >> $LOG
