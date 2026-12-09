#!/bin/bash
# E2 driver on sim1 (LOG section E2). Start with: setsid nohup taskset -c 12-15 bash run_e2.sh > /home/ubuntu/runs/e2/logs/driver.out 2>&1 &
# then cpuguard.py on that session id. At most 4 threads at any time: training (3 threads) runs beside one serial bench
# of the previous model; the Case B leg (4 MPI ranks) and later the subset benches (4 serial at a time) run alone.
# Each step is skipped if its output exists (restartable).
E=/home/ubuntu/runs/e2; W=/home/ubuntu/e0-wt; T=/home/ubuntu/runs/covloop/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1   # whole session runs under taskset -c 12-15
LOG=$E/logs/e2.walltime; PROG=$E/progress.tsv; export BENCH_ROOT=$E/bench
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
. $W/configs/e2/recipe_D6.sh; set +eu
cd $E; [ -f $PROG ] || echo -e "kind\tname\tvalue\tdetail\ttime" > $PROG
echo "driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
bench() { # name model_dir
  [ -f $E/bench/$1_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  bash $W/openfoam/bench1d/run_bench.sh $1_p10 --mode premixed --phi 1.0 --model $2 > $E/bench/$1_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$E/bench/$1_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$1\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $1 S_L $sl $(date -Is)" >> $LOG; }
leg() { # name model_dir
  local C=caseB_e2_$1_2ms; [ -f $E/legs/$C/gate.txt ] && return 0
  bash $T/diskguard.sh $LOG 3
  bash $W/openfoam/e2/run_leg_e2.sh $2 $C > $E/logs/$C.runleg 2>&1
  $P -I $T/leg_gate.py $E/legs/$C > $E/legs/$C/gate.txt 2>&1
  $P -I $W/../covloop-wt/openfoam/covloop/shadow_to_npz.py $E/legs/$C/shadow.npz $E/legs/$C/processor*/shadowDI.csv > $E/legs/$C/shadow.txt 2>&1
  echo -e "leg\t$1\t$(tail -1 $E/legs/$C/gate.txt)\t$(grep 'NO (T0' $E/legs/$C/shadow.txt)\t$(date -Is)" >> $PROG
  echo "leg $1: $(tail -1 $E/legs/$C/gate.txt) $(date -Is)" >> $LOG
  bash $W/openfoam/e2/cleanleg_e2.sh $C >> $LOG 2>&1; }
mkens() { # name members...
  local n=$1; shift; local d=$E/ens/$n; [ -f $d/chemmanifold_model.txt ] && return 0; mkdir -p $d
  cp $E/models/r$1/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# E2 ensemble $n (mean of members $*)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members $#";
    for s in "$@"; do echo "member $E/models/r$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $d/chemmanifold_model.txt; }
prev=""
for i in 0 1 2 3 4 5 6 7; do
  if [ ! -f $E/models/r$i/chemmanifold_model.txt ]; then
    bash $T/diskguard.sh $LOG 3
    echo "train r$i start $(date -Is)" >> $LOG
    ( OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 train_e2 $i > $E/logs/train_r$i.log 2>&1; echo "train r$i rc=$? $(date -Is)" >> $LOG ) &
    tp=$!
  else tp=""; fi
  [ -n "$prev" ] && bench r$prev $E/models/r$prev
  [ -n "$tp" ] && wait $tp
  echo -e "train\tr$i\t$(grep -o 'trained on .*' $E/logs/train_r$i.log | tail -1)\t\t$(date -Is)" >> $PROG
  leg r$i $E/models/r$i
  prev=$i
done
bench r7 $E/models/r7
# ensembles: every subset of size 2, 4 and the 8-member ensemble; 4 serial benches at a time
$P - > $E/ens_subsets.txt <<'EOP'
import itertools
for M in (2, 4, 8):
    for c in itertools.combinations(range(8), M): print("e" + "".join(map(str, c)), *c)
EOP
while read -r n m; do mkens $n $m; done < $E/ens_subsets.txt
leg e01234567 $E/ens/e01234567
while read -r n m; do
  while [ $(jobs -rp | wc -l) -ge 4 ]; do sleep 20; done
  bench $n $E/ens/$n &
  sleep 2
done < $E/ens_subsets.txt
wait
echo "driver done $(date -Is)" >> $LOG
