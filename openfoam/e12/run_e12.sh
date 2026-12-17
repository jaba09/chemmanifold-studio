#!/bin/bash
# E12 driver (docs/experiments/LOG.md section "E12 stronger chained-step (rollout) training", pre-registered f5651b5;
# frozen recipe configs/e12/recipe.sh, scripts from /home/ubuntu/e0-wt as the recipe says).
# 1) train d0..d3 (seeds 1000-1003, paired with E2f c0..c3; 3 threads in one 4-core block each), RE from
#    /home/ubuntu/runs/e12/RE (fixed by the timing smoke, results/e12/README.md);
# 2) per single run (as E2f/E8): 2 ms Case B leg (4 ranks, openfoam/e12/run_leg_e12.sh = E8/E2f leg) + leg_gate +
#    shadow DI, bench premixed phi 1.0 keeping the final fields (openfoam/e2f/run_bench_keep.sh);
# 3) ensemble d0123 (blend mean, member 0's selftest file, built and checked with openfoam/e11/make_mixed.py against
#    lib /home/ubuntu/runs/e11/lib) with the E9/E11 legs (as openfoam/e11/run_e11b.sh, label e12): Case A 25 ms FIXWALL
#    (8 ranks, saves every 2.5 ms), Case B 0.05 -> 0.06 s (4 ranks, started only on a 4-core block idle for 2 min,
#    up to 3 tries), bench phi 1.0 + one-step NO on the ARC22 reference fields, NO budgets.
# Units are direct children of this script; run under openfoam/e11/cpuguard.py --keep none (idle cores only).
# Restartable (every step skips finished outputs). Start (systemd-run, see memory e11b-run) with
#   systemd-run --user --unit=e12-driver --collect -p Nice=19 bash -c 'bash /home/ubuntu/e6-wt/openfoam/e12/run_e12.sh > /home/ubuntu/runs/e12/logs/driver.out 2>&1'
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
X=/home/ubuntu/runs/e12; W0=/home/ubuntu/e0-wt; LOG=$X/logs/e12.walltime; PROG=$X/progress.tsv; FL=$X/failed_legs
L11=/home/ubuntu/runs/e11/lib
mkdir -p $X/models $X/bench $X/legs $X/ens $X/logs
RE=$(cat $X/RE 2>/dev/null); [ "$RE" = 5 ] || [ "$RE" = 10 ] || { echo "no valid $X/RE, stop $(date -Is)" >> $LOG; exit 1; }
echo "E12 driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) e0-wt $(cd $W0; git rev-parse --short HEAD) RE=$RE" >> $LOG
train() { # i cores
  local M=$X/models/d$1
  if [ ! -f $M/chemmanifold_model.txt ]; then
    bash $T/diskguard.sh $LOG 3; echo "train d$1 start $(date -Is) cores $2" >> $LOG
    OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 RE=$RE taskset -c $2 bash -c ". $W0/configs/e12/recipe.sh; train_e12 $1" > $X/logs/train_d$1.log 2>&1
    echo "train d$1 rc=$? $(date -Is)" >> $LOG
    echo -e "train\td$1\t$(grep -o 'trained on .*' $X/logs/train_d$1.log | tail -1)\t\t$(date -Is)" >> $PROG
  fi
  # selftest vectors: as the E2f incident (c0/c2), regenerate with another state draw if the default draw fails
  for s in 1 2 3; do
    [ -f $M/chemmanifold_tests.txt ] && break
    echo "d$1: no selftest file, scripts/29 --seed $s $(date -Is)" >> $LOG
    (cd /home/ubuntu/runs/covloop; taskset -c $2 $P -I $W0/scripts/29_export_moe_tests.py $M general/pairs.npz --seed $s) >> $X/logs/train_d$1.log 2>&1
  done; }
bench() { # cores name model_dir
  [ -f $X/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  BENCH_ROOT=$X/bench taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $X/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$X/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg2() { # cores name model_dir   (E2f/E8 2 ms Case B gate)
  local C=caseB_e12_$2_2ms; [ -f $X/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $X/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e12/run_leg_e12.sh $3 $C > $X/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $X/legs/$C > $X/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $X/legs/$C/shadow.npz $X/legs/$C/processor*/shadowDI.csv > $X/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $X/legs/$C/gate.txt)\t$(grep 'NO (T0' $X/legs/$C/shadow.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $X/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e12/cleanleg_e12.sh $C >> $LOG 2>&1; }
post() { leg2 $1 $2 $3; bench $1 $2 $3; }
legA9() { # as openfoam/e11/run_e11b.sh (= run_e9.sh)
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $2 "" "0.305 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
eval "$(sed -n '/^idle_block()/,/^}/p' $W/openfoam/e11/rerun_caseB.sh)"

# ---- phase 1: trainings (one unit per 4-core block)
pids=()
for i in 0 1 2 3; do ( train $i $((4*i))-$((4*i+3)) ) & pids+=($!); sleep 1; done
wait "${pids[@]}"
for i in 0 1 2 3; do [ -f $X/models/d$i/chemmanifold_tests.txt ] || { echo "d$i has no selftest file, stop $(date -Is)" >> $LOG; exit 1; }; done
echo "trainings done $(date -Is)" >> $LOG

# ---- phase 2: single runs (2 ms Case B gate + bench), one unit each
for i in 0 1 2 3; do ( post $((4*i))-$((4*i+3)) d$i $X/models/d$i ) & sleep 1; done
wait
echo "singles done $(date -Is)" >> $LOG

# ---- phase 3: ensemble d0123 with the E9/E11 legs
export E6LIB=$L11 CHEMLIB=$L11
BASE=$X/ens/d0123; BM="$X/models/d0,$X/models/d1,$X/models/d2,$X/models/d3"
if ! grep -q "selftest passed" $X/logs/make_d0123.log 2>/dev/null; then
  (set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; export LD_LIBRARY_PATH=$L11:$LD_LIBRARY_PATH
   $P -I $W/openfoam/e11/make_mixed.py $L11/libuserChemStep.so $BASE "E12 ensemble d0123 (blend mean of members 0 1 2 3)" \
     $X/models/d0 $X/models/d1 $X/models/d2 $X/models/d3) > $X/logs/make_d0123.log 2>&1
  grep -q "selftest passed" $X/logs/make_d0123.log || { echo "$BASE not verified, stop $(date -Is)" >> $LOG; exit 1; }
fi
echo "ensemble $BASE verified: $(grep -o 'C ensemble vs Python mean[^;]*' $X/logs/make_d0123.log) $(date -Is)" >> $LOG
( legA9 caseA25_e12 8-15 ) & sleep 2
( C=caseB_e12_10ms
  for try in 1 2 3; do
    grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null && ! grep -q "rc=1" $E/legs/$C/log.walltime && break
    [ -d $E/legs/$C ] && mkdir -p $FL && mv $E/legs/$C $FL/${C}_try$((try-1))_$(date +%H%M) && rm -rf $E/legs/${C}_full $E/budget/$C.log
    b=""; while [ -z "$b" ]; do b=$(idle_block); done
    echo "leg $C try $try on idle block $b $(date -Is)" >> $LOG
    legB $C "" $b
  done ) & sleep 2
( bench 4-7 d0123 $BASE; onestep e12 "" ) & sleep 2
wait
echo "E12 driver done $(date -Is)" >> $LOG
