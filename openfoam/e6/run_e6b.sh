#!/bin/bash
# E6b driver (LOG section "E6b", recipe configs/e6/recipe_nox_b.sh). Units: 4 NOx trainings b0-b3 (3 threads);
# then the offline gate (scripts/44_e6_nox.py gate); only if it passes: E6b Case B 10 ms and Case A 25 ms legs (BASE
# legs reused from E6) and one-step NO on the ARC22 reference fields. Same leg/budget functions as run_e6.sh.
# Restartable (skips finished outputs). Guard: openfoam/e6/cpuguard.py with this driver as --extra-driver.
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
NOXD=$E/ens/nox_b; NOX=$NOXD/chemmanifold_model.txt; NM_=$(echo $E/models/b{0,1,2,3} | tr ' ' ',')
echo "E6b driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
trainb() { # i cores
  [ -f $E/models/b$1/chemmanifold_model.txt ] && return 0
  bash $T/diskguard.sh $LOG 3; echo "train b$1 start $(date -Is)" >> $LOG
  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e6/recipe_nox_b.sh; train_nox_b $1" > $E/logs/train_b$1.log 2>&1
  echo "train b$1 rc=$? $(date -Is)" >> $LOG
  echo -e "train\tb$1\t$(grep -o 'trained on .*' $E/logs/train_b$1.log | tail -1)\t$(date -Is)" >> $PROG; }
pids=()
( trainb 0 0-3 ) & pids+=($!); sleep 1; ( trainb 1 4-7 ) & pids+=($!); sleep 1; ( trainb 2 8-11 ) & pids+=($!); sleep 1; ( trainb 3 12-15 ) & pids+=($!)
wait "${pids[@]}"
for i in 0 1 2 3; do [ -f $E/models/b$i/chemmanifold_model.txt ] || { echo "b$i missing, stop $(date -Is)" >> $LOG; exit 1; }; done
mkdir -p $NOXD
{ echo "chemmanifold_ensemble 1"; echo "# E6b NOx ensemble (mean of b0-b3, configs/e6/recipe_nox_b.sh)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
  for i in 0 1 2 3; do echo "member $E/models/b$i/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $NOX
$P -I $W/scripts/44_e6_nox.py gate $NM_ $E/gate_e6b.json > $E/logs/gate_e6b.log 2>&1; g=$?
echo -e "gate\te6b\t$(grep -E '"(sum_ratio|median_relerr|pass)"' $E/gate_e6b.json | tail -3 | tr -d ' \n')\t$(date -Is)" >> $PROG
echo "E6b gate rc=$g $(date -Is)" >> $LOG
if [ $g != 0 ]; then echo "E6b refuted at L0: no legs $(date -Is)" >> $LOG; exit 0; fi
[ -f $E/parity_b/parity.json ] || $P -I $W/scripts/44_e6_nox.py parity $BASE/chemmanifold_model.txt $NOX $R/iter6/pairs_seeded.npz $E/parity_b > $E/logs/parity_b.log 2>&1
( legB caseB_e6b_10ms $NOX 0-3 ) & sleep 2; ( legA caseA25_e6b $NOX 8-15 ) & sleep 2
( onestep e6b $NM_ ) &
for i in 0 1 2 3; do ( onestep b$i $E/models/b$i ) & sleep 1; done
wait
echo "E6b driver done $(date -Is)" >> $LOG
