#!/bin/bash
# E2f driver (docs/experiments/LOG.md "E2f converged joint training"; Javier approved 2026-12-11 09:25 CET).
# 1) train c0..c3 in parallel with the frozen recipe configs/e2/recipe_D6_conv.sh (3 threads each, nice 10, cores 4-6,
#    7-9, 10-12, 13-15; cores 0-3 left to other jobs); 2) per model: 2 ms Case B leg (4 ranks) + leg_gate, bench
#    premixed phi 1.0 keeping the final fields; 3) ensemble c0123 (blend mean) leg + bench. Restartable (skips outputs).
#   setsid nohup bash openfoam/e2f/run_e2f.sh > /home/ubuntu/runs/e2f/logs/driver.out 2>&1 &
E=/home/ubuntu/runs/e2f; W=/home/ubuntu/e0-wt; T=/home/ubuntu/runs/covloop/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench
mkdir -p $E/models $E/bench $E/legs $E/ens $E/logs
LOG=$E/logs/e2f.walltime; PROG=$E/progress.tsv
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
cd $E; echo "driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
train() { # i cores
  [ -f $E/models/c$1/chemmanifold_model.txt ] && return 0
  bash $T/diskguard.sh $LOG 3; echo "train c$1 start $(date -Is) cores $2" >> $LOG
  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e2/recipe_D6_conv.sh; train_e2f $1" > $E/logs/train_c$1.log 2>&1
  echo "train c$1 rc=$? $(date -Is)" >> $LOG
  echo -e "train\tc$1\t$(grep -o 'trained on .*' $E/logs/train_c$1.log | tail -1)\t\t$(date -Is)" >> $PROG; }
bench() { # cores name model_dir
  [ -f $E/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $E/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$E/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg() { # cores name model_dir
  local C=caseB_e2f_$2_2ms; [ -f $E/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e2f/run_leg_e2f.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $E/legs/$C > $E/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I $W/../covloop-wt/openfoam/covloop/shadow_to_npz.py $E/legs/$C/shadow.npz $E/legs/$C/processor*/shadowDI.csv > $E/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $E/legs/$C/gate.txt)\t$(grep 'NO (T0' $E/legs/$C/shadow.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $E/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e2f/cleanleg_e2f.sh $C >> $LOG 2>&1; }
post() { leg $1 $2 $3; bench $1 $2 $3; }
train 0 4-6 & train 1 7-9 & train 2 10-12 & train 3 13-15 & wait
post 4-7 c0 $E/models/c0 & post 8-11 c1 $E/models/c1 & post 12-15 c2 $E/models/c2 & wait
d=$E/ens/c0123; mkdir -p $d
if [ ! -f $d/chemmanifold_model.txt ]; then
  cp $E/models/c0/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# E2f ensemble c0123 (mean of members 0 1 2 3)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $E/models/c$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt
fi
post 4-7 c3 $E/models/c3 & post 8-11 c0123 $d & wait
echo "driver done $(date -Is)" >> $LOG
