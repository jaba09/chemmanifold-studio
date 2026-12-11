#!/bin/bash
# E6 driver (docs/experiments/LOG.md section "E6"; recipe configs/e6/recipe_nox.sh). Start with
#   setsid nohup bash openfoam/e6/run_e6.sh > /home/ubuntu/runs/e6/logs/driver.out 2>&1 &
# and openfoam/e6/cpuguard.py LOG DRIVER_PID SID (E2 guard v4 + 8-rank units). Restartable: every step skips
# finished outputs. Units (direct children of this script, oldest first get cores): 4 NOx trainings (3 threads),
# BASE Case B 10 ms (4 ranks), BASE Case A 25 ms (8 ranks); after the trainings: NOx ensemble + parity, E6 Case B
# and Case A legs, one-step NO on the ARC22 reference fields (BASE, E6, each NOx member).
E=/home/ubuntu/runs/e6; W=/home/ubuntu/e6-wt; R=/home/ubuntu/runs/covloop; T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
NB=$R/nobudget; BASE=/home/ubuntu/runs/e2/ens/e0123; BM=$(echo /home/ubuntu/runs/e2/models/r{0,1,2,3} | tr ' ' ',')
NOXD=$E/ens/nox; NOX=$NOXD/chemmanifold_model.txt; NM_=$(echo $E/models/n{0,1,2,3} | tr ' ' ',')
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
FMA="flowRatePatch(name=wall-fff-fluid-exhaust),flowRatePatch(name=outlet-lab)"; NMA="outletNOx_wall-fff-fluid-exhaust,outletNOx_outlet-lab"
VB=$R/caseB_moe_hrr/anal/0.052/V; VA=$R/caseA_diag/0.3075/V
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
LOG=$E/logs/e6.walltime; PROG=$E/progress.tsv; mkdir -p $E/{logs,legs,models,ens,onestep,budget}
set +eu
echo "driver start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
train() { # i cores
  [ -f $E/models/n$1/chemmanifold_model.txt ] && return 0
  bash $T/diskguard.sh $LOG 3; echo "train n$1 start $(date -Is)" >> $LOG
  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 taskset -c $2 bash -c ". $W/configs/e6/recipe_nox.sh; train_nox $1" > $E/logs/train_n$1.log 2>&1
  echo "train n$1 rc=$? $(date -Is)" >> $LOG
  echo -e "train\tn$1\t$(grep -o 'trained on .*' $E/logs/train_n$1.log | tail -1)\t$(date -Is)" >> $PROG; }
budget() { # name case_ascii times(space) V depth [extra args...]  -> $E/budget/name.json
  local n=$1 c=$2 ts=$3 v=$4 d=$5; shift 5
  [ -f $E/budget/$n.json ] && return 0
  $P -I $W/scripts/34_no_budget.py $c $BM --times $ts --V $v --depth $d --np 4 --out $E/budget/$n.json "$@" > $E/budget/$n.log 2>&1
  echo -e "budget\t$n\t$(grep -o 'ratio [0-9.]*; T>1500 K [0-9.]*' $E/budget/$n.log | tr '\n' ' ')\t$(date -Is)" >> $PROG; }
legB() { # name nox(or "") cores
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh B $BASE $C 0.06 0.0001 $3 "$2" "0.052 0.0595 0.06" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  local nx=(); [ -n "$2" ] && nx=(--nox $NM_)
  budget $C $E/legs/${C}_full "0.0595 0.06" $VB 5e-5 --pairs --leg $E/legs/$C "${nx[@]}"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
legA() { # name nox(or "") cores
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $3 "$2" "0.31 0.3125 0.32 0.325" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  local nx=(); [ -n "$2" ] && nx=(--nox $NM_)
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA" "${nx[@]}"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
onestep() { # label nox-dirs(or "")  -> one-step NO on the ARC22 reference fields, Case B 50 ms and Case A 0.31 s
  local nx=(); [ -n "$2" ] && nx=(--nox $2)
  budget ref_B_$1 $NB/caseB_smoke50_ref 0.05 $NB/caseB_smoke50_ref/0.05/V 5e-5 "${nx[@]}"
  budget ref_A_$1 $R/caseA_arc22_ctrl_fix_full 0.31 $VA 2e-5 "${nx[@]}"; }

# ---- phase 1: trainings + BASE legs (the guard gives the trainings the cores first)
pids=()
( train 0 0-3 ) & pids+=($!); ( train 1 8-11 ) & pids+=($!); ( train 2 12-15 ) & pids+=($!); ( train 3 4-7 ) & pids+=($!)
sleep 2; ( legB caseB_base_10ms "" 0-3 ) & sleep 2; ( legA caseA25_base "" 0-7 ) & sleep 2; ( onestep base "" ) &
wait "${pids[@]}"
# ---- phase 2: NOx ensemble, parity, E6 legs, member one-steps
for i in 0 1 2 3; do [ -f $E/models/n$i/chemmanifold_model.txt ] || { echo "n$i missing, stop $(date -Is)" >> $LOG; exit 1; }; done
mkdir -p $NOXD
{ echo "chemmanifold_ensemble 1"; echo "# E6 NOx ensemble (mean of n0-n3, configs/e6/recipe_nox.sh)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
  for i in 0 1 2 3; do echo "member $E/models/n$i/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $NOX
[ -f $E/parity/parity.json ] || $P -I $W/scripts/44_e6_nox.py parity $BASE/chemmanifold_model.txt $NOX $R/iter6/pairs_seeded.npz $E/parity > $E/logs/parity.log 2>&1
echo "parity rc=$? $(date -Is)" >> $LOG
( legB caseB_e6_10ms $NOX 4-7 ) & sleep 2; ( legA caseA25_e6 $NOX 8-15 ) & sleep 2
( onestep e6 $NM_ ) &
for i in 0 1 2 3; do ( onestep n$i $E/models/n$i ) & sleep 1; done
wait
echo "driver done $(date -Is)" >> $LOG
