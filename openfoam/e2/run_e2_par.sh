#!/bin/bash
# E2 parallel driver (from 2026-12-10 11:45, Javier: use the idle cores; up to 15 of 16 while his jobs are idle).
# Replaces run_e2.sh after r0-r3 (run_e2.sh was stopped while r4 trained; r4's training keeps running in its session).
# Slots (taskset core sets): r4 12-15 (already training), r5 0-3, r6 4-7, r7 8-11; each model: train (3 threads, frozen
# recipe) -> Case B 2 ms leg (4 ranks, same as r0-r3) -> bench, on its own core set. Then the 8-member leg on 12-15 and
# the 98 subset benches, at most 11 at a time on cores 0-10. Start with: setsid nohup bash run_e2_par.sh > ... &
# Restartable: every step skips finished outputs. cpuguard.py stops everything outside 12-15 when other jobs need > 1 core.
E=/home/ubuntu/runs/e2; W=/home/ubuntu/e0-wt; T=/home/ubuntu/runs/covloop/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
LOG=$E/logs/e2.walltime; PROG=$E/progress.tsv; export BENCH_ROOT=$E/bench
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
. $W/configs/e2/recipe_D6.sh; set +eu
cd $E; echo "par driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
bench() { # cores name model_dir
  [ -f $E/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/bench1d/run_bench.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $E/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$E/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
leg() { # cores name model_dir
  local C=caseB_e2_$2_2ms; [ -f $E/legs/$C/gate.txt ] && return 0
  while pgrep -f "run_leg_e2.sh $3 $C" > /dev/null; do sleep 20; done   # leg already running (r4, started by run_e2.sh)
  if ! grep -q "^end" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/e2/run_leg_e2.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $E/legs/$C > $E/legs/$C/gate.txt 2>&1
  taskset -c $1 $P -I $W/../covloop-wt/openfoam/covloop/shadow_to_npz.py $E/legs/$C/shadow.npz $E/legs/$C/processor*/shadowDI.csv > $E/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $E/legs/$C/gate.txt)\t$(grep 'NO (T0' $E/legs/$C/shadow.txt)\t$(date -Is)" >> $PROG
  echo "leg $2: $(tail -1 $E/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e2/cleanleg_e2.sh $C >> $LOG 2>&1; }
mkens() { local n=$1; shift; local d=$E/ens/$n; [ -f $d/chemmanifold_model.txt ] && return 0; mkdir -p $d
  cp $E/models/r$1/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# E2 ensemble $n (mean of members $*)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members $#";
    for s in "$@"; do echo "member $E/models/r$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt; }
model() { # i cores
  local i=$1 c=$2
  if [ $i = 4 ]; then  # r4 trains in the old run_e2.sh session
    while ! grep -q "train r4 rc=" $LOG; do sleep 30; done
  elif [ ! -f $E/models/r$i/chemmanifold_model.txt ]; then
    bash $T/diskguard.sh $LOG 3; echo "train r$i start $(date -Is) cores $c" >> $LOG
    OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $c bash -c ". $W/configs/e2/recipe_D6.sh; train_e2 $i" > $E/logs/train_r$i.log 2>&1
    echo "train r$i rc=$? $(date -Is)" >> $LOG
  fi
  echo -e "train\tr$i\t$(grep -o 'trained on .*' $E/logs/train_r$i.log | tail -1)\t\t$(date -Is)" >> $PROG
  leg $c r$i $E/models/r$i; bench $c r$i $E/models/r$i; }
model 4 12-15 & model 5 0-3 & model 6 4-7 & model 7 8-11 & wait
$P - > $E/ens_subsets.txt <<'EOP'
import itertools
for M in (2, 4, 8):
    for c in itertools.combinations(range(8), M): print("e" + "".join(map(str, c)), *c)
EOP
while read -r n m; do mkens $n $m; done < $E/ens_subsets.txt
leg 12-15 e01234567 $E/ens/e01234567 &
while read -r n m; do
  while [ $(jobs -rp | wc -l) -ge 12 ]; do sleep 10; done   # leg + at most 11 benches
  bench 0-10 $n $E/ens/$n & sleep 1
done < $E/ens_subsets.txt
wait
echo "par driver done $(date -Is)" >> $LOG
