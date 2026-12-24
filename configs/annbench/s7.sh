#!/bin/bash
# ANNBENCH stage S7 = NO after the network step (LOG "ANNBENCH S7", pre-registered cd96b3d).
#   S7a: S4 ens_resfilm + noxSubModel on (lib4): 1D bench (phi 0.7/1.0/1.3 + mixing layer), Case B 10 ms, Case A 25 ms
#        (legs exactly as S5; scripts openfoam/annbench/s7/*_s7.sh = S5 copies with root s7/legs, lib4, NOXSUB).
#   S7b: resfilm retrained with --w-nox 10 (seeds 1000-1003, S3 split and flags), scored (scripts 52 + 54), exported,
#        bench + Case B 2 ms (as S4, lib4, no noxsub).
# S6 has priority: nothing here starts before S6 training ends ("train done" in s6/progress.tsv); all on cores 8-15
# at nice 19. Resumable: every unit skips itself when its output exists. Disk >= 5 GB before each CFD unit.
# usage: setsid nohup bash configs/annbench/s7.sh > /home/ubuntu/runs/annbench/s7/driver.out 2>&1 &
set -u
O=/home/ubuntu/runs/annbench; E=$O/s7; S3=$O/s3; W=${W:-/home/ubuntu/annbench-eh-wt}; R=/home/ubuntu/runs/covloop
T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python; D=$W/openfoam/annbench/s7; L=$E/legs
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
ENS=$O/s4/ens/ens_resfilm
mkdir -p $E/models $E/ens $E/bench $E/logs $L
LOG=$E/walltime.log; PROG=$E/progress.tsv
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "S7 driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
diskok() { while [ "$(df --output=avail -BG /home | tail -1 | tr -dc 0-9)" -lt 5 ]; do
  echo "disk < 5 GB, waiting $(date -Is)" >> $LOG; sleep 600; done; }
[ -n "${NOWAIT:-}" ] || until grep -q "^train" $O/s6/progress.tsv 2>/dev/null; do sleep 300; done
echo "S7 CFD/training start (NOWAIT=${NOWAIT:-}) $(date -Is)" >> $LOG

bench() { # cores name model tag args...
  local c=$1 n=$2 m=$3 t=$4; shift 4
  [ -f $E/bench/${n}_$t/summary.json ] && return 0
  diskok
  BENCH_ROOT=$E/bench CHEMLIB=$O/lib4 taskset -c $c bash $W/openfoam/bench1d/run_bench.sh ${n}_$t "$@" --model $m \
    > $E/bench/${n}_$t.out 2>&1
  echo -e "bench\t$n\t$t\t$(cat $E/bench/${n}_$t/summary.json 2>/dev/null | tr -d '\n' | cut -c1-300)\t$(date -Is)" >> $PROG; }
bench4() { # cores name model extra-args
  local c=$1 n=$2 m=$3; shift 3
  bench $c $n $m p10 --mode premixed --phi 1.0 "$@" & bench $c $n $m p07 --mode premixed --phi 0.7 "$@" &
  bench $c $n $m p13 --mode premixed --phi 1.3 "$@" & bench $c $n $m mix --mode mixlayer "$@" & wait; }
legB10() { # cores (S7a Case B 10 ms, as S5 legB)
  local C=caseB_ab_ens_resfilm_noxsub_10ms; [ -f $L/$C/gate.txt ] && return 0
  diskok; echo "legB $C start $(date -Is)" >> $LOG
  NOXSUB=1 taskset -c $1 nice -n 19 bash $D/run_legB_s7.sh $ENS $C 0.06 > $E/logs/$C.runleg 2>&1; echo "legB $C rc=$? $(date -Is)" >> $LOG
  taskset -c $1 $P -I $T/leg_gate.py $L/$C > $L/$C/gate.txt 2>&1
  taskset -c $1 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  echo -e "legB\tens_resfilm_noxsub\t$(tail -1 $L/$C/gate.txt)\t$(date -Is)" >> $PROG; }
legA25() { # cores (S7a Case A 25 ms, as S5 legA, FIXWALL)
  local C=caseA25_ab_ens_resfilm_noxsub; [ -f $E/score_$C.txt ] && return 0
  diskok; echo "legA $C start $(date -Is)" >> $LOG
  NOXSUB=1 FIXWALL=1 taskset -c $1 bash $D/run_legA_s7.sh $ENS $C 0.325 0.0025 $1 > $E/logs/$C.runleg 2>&1; echo "legA $C rc=$? $(date -Is)" >> $LOG
  taskset -c $1 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  taskset -c $1 nice -n 19 bash $D/prepA_s7.sh $C 0.305 0.31 0.315 0.32 0.325 > $E/logs/prepA_$C.log 2>&1
  taskset -c $1 $P -I $T/scoreA.py $R/caseA_arc22_ctrl_fix_ascii $L/${C}_ascii --times 0.305 0.31 0.315 0.32 0.325 \
    --V $R/caseA_diag/0.3075/V --Cx $R/caseA_diag/0.3075/Cx > $E/score_$C.txt 2>&1
  echo -e "legA\tens_resfilm_noxsub\t$(tail -1 $L/$C/log.walltime)\t$(date -Is)" >> $PROG; }
job() { # seed (S7b training, S3 flags + --w-nox 10)
  local d=$E/models/resfilm_nox_s$1
  [ -f $d/DONE ] && return 0
  mkdir -p $d
  (cd $R && nice -n 19 $P -I $W/scripts/51_annbench_train.py $d $S3/split/train.npz --family resfilm --seed $1 \
    --threads 1 --epochs 30 --time-cap-h 7 --segments general/segments.npz --w-nox 10 --nox-tmin 1500 --nox-eps 0.05) \
    > $d/stdout.log 2>&1 || return 1
  touch $d/DONE
}
export -f job; export R P W E S3

s7b() { # cores 12-15
  for s in 1000 1001 1002 1003; do echo $s; done \
    | taskset -c 12-15 xargs -P 4 -L1 bash -c 'job $0 || echo "FAILED resfilm_nox $0" >> $E/failed.txt'
  echo -e "train_nox\tdone\t$(date -Is)" >> $PROG
  local M=$(ls -d $E/models/resfilm_nox_s*/DONE 2>/dev/null | xargs -n1 dirname)
  [ $(echo "$M" | wc -w) -eq 4 ] || { echo "S7b: fewer than 4 members, stop S7b" >> $LOG; return 1; }
  if [ ! -f $E/scores_s7b.csv ]; then
    taskset -c 12-15 nice -n 19 $P -I $W/scripts/52_annbench_score.py $S3/split/heldout.npz --models $M \
      --ens "ens_resfilm_nox=$(echo $M | tr ' ' ',')" --g0 --out $E/scores_s7b.csv > $E/score_s7b.log 2>&1
    (cd $R && taskset -c 12-15 nice -n 19 $P -I $W/scripts/54_s7_noxsub_offline.py $S3/split/heldout.npz \
      --ens "$(echo $M | tr ' ' ',')" --parity 0 --lib $E/libarc_noxsub.so --out $E/offline_s7b.json) > $E/offline_s7b.log 2>&1
    echo -e "score_nox\tdone\t$(date -Is)" >> $PROG
  fi
  for d in $M; do
    [ -f $d/chemmanifold_tests.txt ] || $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
      || { echo "EXPORT FAILED $d" >> $LOG; return 1; }
  done
  local e=$E/ens/ens_resfilm_nox; mkdir -p $e
  if [ ! -f $e/chemmanifold_model.txt ]; then
    cp $E/models/resfilm_nox_s1000/chemmanifold_tests.txt $e/
    { echo "chemmanifold_ensemble 1"; echo "# ANNBENCH S7b ensemble ens_resfilm_nox (mean of resfilm --w-nox 10 seeds 1000-1003)"
      echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4"
      for s in 1000 1001 1002 1003; do echo "member $E/models/resfilm_nox_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done
    } > $e/chemmanifold_model.txt
  fi
  bench4 12-15 ens_resfilm_nox $e
  local C=caseB_ab_ens_resfilm_nox_2ms
  if [ ! -f $O/legs/$C/gate.txt ]; then
    diskok
    grep -q "^end" $O/legs/$C/log.walltime 2>/dev/null || \
      CHEMLIB=$O/lib4 taskset -c 12-15 bash $W/openfoam/annbench/run_leg_ab.sh $e $C > $E/logs/$C.runleg 2>&1
    taskset -c 12-15 $P -I $T/leg_gate.py $O/legs/$C > $O/legs/$C/gate.txt 2>&1
    echo -e "leg\tens_resfilm_nox\t$(tail -1 $O/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
    bash $W/openfoam/annbench/cleanleg_ab.sh $C >> $LOG 2>&1 || true
  fi; }

( bench4 8-11 ens_resfilm_noxsub $ENS --noxsub; legB10 8-11 ) & a=$!
( s7b ) & b=$!
wait $a $b
legA25 8-15
echo "S7 done $(date -Is)" >> $LOG
