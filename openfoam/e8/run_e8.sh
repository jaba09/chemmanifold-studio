#!/bin/bash
# E8 driver (docs/experiments/LOG.md section "E8", pre-registered bf00c44; recipe configs/e8/recipe.sh).
# Needs /home/ubuntu/runs/e8/pairs_e8.npz (scripts/45_e8_explore.py). 1) train e0..e3 (3 threads, seeds 1000-1003,
# paired with E2f c0..c3); 2) per model: 2 ms Case B leg (4 ranks, openfoam/e8/run_leg_e8.sh = E2f leg) + leg_gate,
# bench premixed phi 1.0 keeping the final fields (openfoam/e2f/run_bench_keep.sh); 3) ensemble e0123 (blend mean) leg
# + bench. Same functions as openfoam/e2f/run_e2f.sh. Restartable. Units are children of this script (cpuguard).
E=/home/ubuntu/runs/e8; W=/home/ubuntu/e6-wt; T=/home/ubuntu/runs/covloop/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench
mkdir -p $E/models $E/bench $E/legs $E/ens $E/logs
LOG=$E/logs/e8.walltime; PROG=$E/progress.tsv
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
cd $E; echo "driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
[ -f $E/pairs_e8.npz ] || { echo "no pairs_e8.npz, stop $(date -Is)" >> $LOG; exit 1; }
train() { # i cores
  [ -f $E/models/e$1/chemmanifold_model.txt ] && return 0
  bash $T/diskguard.sh $LOG 3; echo "train e$1 start $(date -Is) cores $2" >> $LOG
  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e8/recipe.sh; train_e8 $1" > $E/logs/train_e$1.log 2>&1
  echo "train e$1 rc=$? $(date -Is)" >> $LOG
  echo -e "train\te$1\t$(grep -o 'trained on .*' $E/logs/train_e$1.log | tail -1)\t\t$(date -Is)" >> $PROG; }
bench() { # cores name model_dir
  [ -f $E/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $E/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$E/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg() { # cores name model_dir
  local C=caseB_e8_$2_2ms; [ -f $E/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e8/run_leg_e8.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $E/legs/$C > $E/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $E/legs/$C/shadow.npz $E/legs/$C/processor*/shadowDI.csv > $E/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $E/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $E/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e8/cleanleg_e8.sh $C >> $LOG 2>&1; }
post() { leg $1 $2 $3; bench $1 $2 $3; }
pids=()
( train 0 0-3 ) & pids+=($!); sleep 1; ( train 1 4-7 ) & pids+=($!); sleep 1; ( train 2 8-11 ) & pids+=($!); sleep 1; ( train 3 12-15 ) & pids+=($!)
wait "${pids[@]}"
for i in 0 1 2 3; do ( post 0-3 e$i $E/models/e$i ) & sleep 1; done
d=$E/ens/e0123; mkdir -p $d
if [ ! -f $d/chemmanifold_model.txt ]; then
  cp $E/models/e0/chemmanifold_tests.txt $d/ 2>/dev/null
  { echo "chemmanifold_ensemble 1"; echo "# E8 ensemble e0123 (mean of members 0 1 2 3)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $E/models/e$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt
fi
( post 0-3 e0123 $d ) &
wait
echo "driver done $(date -Is)" >> $LOG
