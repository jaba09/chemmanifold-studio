#!/bin/bash
# E2g driver (docs/experiments/LOG.md "E2g drift-direction exploration"). Waits until the E6 driver has finished and
# >= 12 cores are idle (E2g must not displace other jobs), then: 1) drift pairs (scripts/45, 12 processes, smoke first);
# 2) train g0..g3 in parallel (configs/e2/recipe_D6_conv_drift.sh, 3 threads, nice 10, cores 4-6/7-9/10-12/13-15);
# if 29_export_moe_tests fails (C core clamps an unphysical step, E2f incident) the selftest draw is retried with
# --seed 1..5; 3) per model: 2 ms Case B leg + leg_gate, bench phi 1.0 keeping fields; 4) ensemble g0123 leg + bench.
#   setsid nohup bash openfoam/e2g/run_e2g.sh [WAIT_PID] > /home/ubuntu/runs/e2g/logs/driver.out 2>&1 &
E=/home/ubuntu/runs/e2g; W=/home/ubuntu/e0-wt; T=/home/ubuntu/runs/covloop/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
R=/home/ubuntu/runs/covloop; WAIT_PID=${1:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench
mkdir -p $E/models $E/bench $E/legs $E/ens $E/logs
LOG=$E/logs/e2g.walltime; PROG=$E/progress.tsv
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
cd $E; echo "driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) wait_pid=$WAIT_PID" >> $LOG
if [ -n "$WAIT_PID" ]; then while kill -0 $WAIT_PID 2>/dev/null; do sleep 60; done; echo "wait pid $WAIT_PID gone $(date -Is)" >> $LOG; fi
# idle check: 1-min load < 4 for 5 consecutive minutes
n=0; while [ $n -lt 5 ]; do l=$(cut -d' ' -f1 /proc/loadavg); if [ "$(echo "$l < 4" | bc)" = 1 ]; then n=$((n+1)); else n=0; fi; sleep 60; done
echo "machine idle $(date -Is)" >> $LOG
OWN="$(ls -d /home/ubuntu/runs/e2/diag/bench/r[0-7]_p10/0.01 /home/ubuntu/runs/e2f/bench/c[0-3]_p10/0.01)"
if [ ! -f $E/pairs_drift.npz ]; then
  echo "sampling smoke $(date -Is)" >> $LOG
  ( cd $E && nice -n 10 $P -I $W/scripts/45_drift_sampling.py $E/smoke_drift.npz --own $OWN --arc-ref /home/ubuntu/runs/h9/arc22_p10_ref/0.01 --n-states 240 --np 12 ) > $E/logs/sampling_smoke.log 2>&1 || { echo "smoke FAILED $(date -Is)" >> $LOG; exit 1; }
  echo "sampling full start $(date -Is)" >> $LOG
  ( cd $E && nice -n 10 $P -I $W/scripts/45_drift_sampling.py $E/pairs_drift.npz --own $OWN --arc-ref /home/ubuntu/runs/h9/arc22_p10_ref/0.01 --n-states 125000 --np 12 ) > $E/logs/sampling.log 2>&1 || { echo "sampling FAILED $(date -Is)" >> $LOG; exit 1; }
  echo "sampling done $(date -Is) $(tail -1 $E/logs/sampling.log)" >> $LOG
fi
train() { # i cores
  [ -f $E/models/g$1/chemmanifold_model.txt ] && [ -f $E/models/g$1/chemmanifold_tests.txt ] && return 0
  if [ ! -f $E/models/g$1/chemmanifold_model.txt ]; then
    bash $T/diskguard.sh $LOG 3; echo "train g$1 start $(date -Is) cores $2" >> $LOG
    OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e2/recipe_D6_conv_drift.sh; train_e2g $1" > $E/logs/train_g$1.log 2>&1
    echo "train g$1 rc=$? $(date -Is)" >> $LOG
  fi
  local s=1; while [ ! -f $E/models/g$1/chemmanifold_tests.txt ] && [ $s -le 5 ]; do
    rm -f $E/models/g$1/chemmanifold_tests.txt.tmp
    (cd $R && taskset -c $2 $P -I $W/scripts/29_export_moe_tests.py $E/models/g$1 general/pairs.npz --seed $s) >> $E/logs/train_g$1.log 2>&1
    echo "selftest g$1 seed $s: $( [ -f $E/models/g$1/chemmanifold_tests.txt ] && echo written || echo failed) $(date -Is)" >> $LOG; s=$((s+1)); done
  echo -e "train\tg$1\t$(grep -o 'trained on .*' $E/logs/train_g$1.log | tail -1)\t\t$(date -Is)" >> $PROG; }
bench() { # cores name model_dir
  [ -f $E/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $E/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$E/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg() { # cores name model_dir
  local C=caseB_e2g_$2_2ms; [ -f $E/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e2g/run_leg_e2g.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $E/legs/$C > $E/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I $W/../covloop-wt/openfoam/covloop/shadow_to_npz.py $E/legs/$C/shadow.npz $E/legs/$C/processor*/shadowDI.csv > $E/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $E/legs/$C/gate.txt)\t$(grep 'NO (T0' $E/legs/$C/shadow.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $E/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e2g/cleanleg_e2g.sh $C >> $LOG 2>&1; }
post() { leg $1 $2 $3; bench $1 $2 $3; }
train 0 4-6 & train 1 7-9 & train 2 10-12 & train 3 13-15 & wait
post 4-7 g0 $E/models/g0 & post 8-11 g1 $E/models/g1 & post 12-15 g2 $E/models/g2 & wait
d=$E/ens/g0123; mkdir -p $d
if [ ! -f $d/chemmanifold_model.txt ]; then
  cp $E/models/g0/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# E2g ensemble g0123 (mean of members 0 1 2 3)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $E/models/g$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt
fi
post 4-7 g3 $E/models/g3 & post 8-11 g0123 $d & wait
echo "driver done $(date -Is)" >> $LOG
