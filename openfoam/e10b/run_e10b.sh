#!/bin/bash
# E10b driver (docs/experiments/LOG.md section "E10b", pre-registered 31c5c9e; recipe configs/e10b/recipe.sh).
# = openfoam/e10/run_e10.sh with runs/e10b, models b0..b3, ensemble b0123, labels e10b; the pairs file stays runs/e10.
# At the end it runs openfoam/e10b/finish_e10b.sh (scorer scripts/50_e10b_score.py, commit, push, report flag).
# Needs /home/ubuntu/runs/e10/pairs_e10.npz (scripts/48_e10_explore.py). Start with
#   setsid nohup bash openfoam/e10b/run_e10b.sh > /home/ubuntu/runs/e10b/logs/driver.out 2>&1 &
# and openfoam/e6/cpuguard.py LOG DRIVER_PID SID. Restartable: every step skips finished outputs.
# 1) train b0..b3 (3 threads, seeds 1000-1003, paired with E2f c0..c3 and E10 a0..a3), as run_e8.sh;
# 2) ensemble b0123 (blend mean); then three units:
#    - Case A 25 ms FIXWALL, 8 ranks, exactly as E9 (legA9 of openfoam/e9/run_e9.sh, run_leg_e6.sh, saves every
#      2.5 ms, NO budget on own fields) -> /home/ubuntu/runs/e6/legs/caseA25_e10b{,_full}
#    - Case B 0.05 -> 0.06 s, 4 ranks, exactly as E9 (legB of run_e6.sh) -> /home/ubuntu/runs/e6/legs/caseB_e10b_10ms
#    - per single b_i and for b0123: 2 ms Case B leg (E8 leg, openfoam/e10b/run_leg_e10b.sh) + leg_gate, bench premixed
#      phi 1.0 keeping the final fields (openfoam/e2f/run_bench_keep.sh, BENCH_ROOT runs/e10b/bench); then one-step
#      NO on the ARC22 reference fields (onestep of run_e6.sh, label e10b).
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
X=/home/ubuntu/runs/e10b; LOG=$X/logs/e10b.walltime; PROG=$X/progress.tsv
BASE=$X/ens/b0123; BM=$(echo $X/models/b{0,1,2,3} | tr ' ' ',')
export BENCH_ROOT=$X/bench
mkdir -p $X/models $X/bench $X/legs $X/ens $X/logs
echo "E10b driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) model $BASE" >> $LOG
[ -f /home/ubuntu/runs/e10/pairs_e10.npz ] || { echo "no pairs_e10.npz, stop $(date -Is)" >> $LOG; exit 1; }
train() { # i cores
  [ -f $X/models/b$1/chemmanifold_model.txt ] && return 0
  bash $T/diskguard.sh $LOG 3; echo "train b$1 start $(date -Is) cores $2" >> $LOG
  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e10b/recipe.sh; train_e10b $1" > $X/logs/train_b$1.log 2>&1
  echo "train b$1 rc=$? $(date -Is)" >> $LOG
  echo -e "train\tb$1\t$(grep -o 'trained on .*' $X/logs/train_b$1.log | tail -1)\t\t$(date -Is)" >> $PROG; }
bench() { # cores name model_dir
  [ -f $X/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $X/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$X/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg2() { # cores name model_dir
  local C=caseB_e10b_$2_2ms; [ -f $X/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $X/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e10b/run_leg_e10b.sh $3 $C > $X/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $X/legs/$C > $X/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $X/legs/$C/shadow.npz $X/legs/$C/processor*/shadowDI.csv > $X/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $X/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $X/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e10b/cleanleg_e10b.sh $C >> $LOG 2>&1; }
legA9() { # as legA of run_e6.sh, with saves every 2.5 ms kept (= openfoam/e9/run_e9.sh)
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $2 "" "0.305 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325" > $X/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
pids=()
( train 0 0-3 ) & pids+=($!); sleep 1; ( train 1 4-7 ) & pids+=($!); sleep 1; ( train 2 8-11 ) & pids+=($!); sleep 1; ( train 3 12-15 ) & pids+=($!)
wait "${pids[@]}"
for i in 0 1 2 3; do [ -f $X/models/b$i/chemmanifold_model.txt ] || { echo "b$i missing, stop $(date -Is)" >> $LOG; exit 1; }; done
d=$BASE; mkdir -p $d
if [ ! -f $d/chemmanifold_model.txt ]; then
  cp $X/models/b0/chemmanifold_tests.txt $d/  # 15 Dec fix: was models/a0 (absent in runs/e10b): no selftest file, every b0123 CFD leg aborted at start
  { echo "chemmanifold_ensemble 1"; echo "# E10b ensemble b0123 (mean of members 0 1 2 3)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $X/models/b$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt
fi
( legA9 caseA25_e10b 8-15 ) & sleep 2
( legB caseB_e10b_10ms "" 4-7 ) & sleep 2
( for i in 0 1 2 3; do leg2 0-3 b$i $X/models/b$i; bench 0-3 b$i $X/models/b$i; done
  leg2 0-3 b0123 $d; bench 0-3 b0123 $d; onestep e10b "" ) &
wait
echo "E10b driver done $(date -Is)" >> $LOG
bash $W/openfoam/e10b/finish_e10b.sh >> $LOG 2>&1
