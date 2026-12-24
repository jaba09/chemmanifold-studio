#!/bin/bash
# ANNBENCH S11 (LOG "ANNBENCH S11"): one ResNet-FiLM per species (family ssfilm, 22 single-output nets, 910,734 parameters)
# vs the S10 all-outputs ResNet-FiLM (912,022). Train seeds 1000-1003 -> score -> export -> bench + Case B 2 ms ->
# Case B 10 ms + Case A 25 ms, also for the S10 resfilm control, which never got long legs. Resumable per unit.
# Needs: library $O/lib_s11 built from this branch (Allwmake -arc). Never writes to s3/, s10/ or lib3.
# Slots on cores 12-13 and 14-15 start at once; slots 0-3, 4-7 and everything after training wait for the S10 long legs.
# usage: setsid nohup bash configs/annbench/s11.sh > /home/ubuntu/runs/annbench/s11/driver.out 2>&1 &
set -u
O=/home/ubuntu/runs/annbench; E=$O/s11; S10=$O/s10; S3=$O/s3; W=${W:-/home/ubuntu/annbench-s11-wt}
R=/home/ubuntu/runs/covloop; T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python; D=$W/openfoam/annbench/s11
CW=/home/ubuntu/covloop-wt/openfoam/covloop; L=$E/long/legs
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
SEEDS="1000 1001 1002 1003"
mkdir -p $E/models $E/ens $E/bench $E/logs $L $O/legs
LOG=$E/walltime.log; PROG=$E/progress.tsv
exec 9> $E/driver.lock; flock -n 9 || { echo "another S11 driver is running"; exit 1; }
rm -rf $E/models/*/CLAIM
echo "S11 start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
[ -f $O/lib_s11/libuserChemStep.so ] || { echo "lib_s11 not built" | tee -a $LOG; exit 1; }
diskok() { while [ "$(df --output=avail -BG /home | tail -1 | tr -dc 0-9)" -lt 5 ]; do
  echo "disk < 5 GB, waiting $(date -Is)" >> $LOG; sleep 600; done; }
s10free() { until grep -q "^S10 long done" $S10/long/walltime.log 2>/dev/null; do sleep 300; done; }

# 1) training: S10 recipe (75 epochs, lr 1e-3, guard, plateau rule); the wall cap is 45 h because grouped nets train slower
slot() { # cores threads
  local s d
  for s in $SEEDS; do
    d=$E/models/ssfilm_s$s; mkdir -p $d
    [ -f $d/DONE ] && continue
    ( set -C; : > $d/CLAIM ) 2>/dev/null || continue     # not mkdir: uutils mkdir on sim1 lets two racing slots both win
    echo "train s$s on $1 start $(date -Is)" >> $LOG
    if (cd $R && OMP_NUM_THREADS=$2 MKL_NUM_THREADS=$2 OPENBLAS_NUM_THREADS=$2 taskset -c $1 nice -n 19 \
        $P -I $W/scripts/51_annbench_train.py $d $S3/split/train.npz --family ssfilm --seed $s --threads $2 \
        --epochs 75 --plateau-epochs 10 --plateau-tol 0.005 --time-cap-h 45 --segments general/segments.npz \
        --lr 1e-3 --div-guard) > $d/stdout.log 2>&1
    then touch $d/DONE; echo -e "train\ts$s\t$(date -Is)" >> $PROG
    else echo "FAILED train s$s $(date -Is)" | tee -a $LOG >> $E/failed.txt; fi
  done; }
slot 12-13 2 & slot 14-15 2 & ( s10free; slot 0-3 4 ) & ( s10free; slot 4-7 4 ) & wait
for s in $SEEDS; do [ -f $E/models/ssfilm_s$s/DONE ] || { echo "S11 stop: member s$s missing" >> $LOG; exit 1; }; done

# 2) offline scores, both ensembles in one run so that the cost figures are comparable
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
dirs() { local a=""; for s in $SEEDS; do a="$a,$1/$2_s$s"; done; echo ${a#,}; }
[ -f $E/scores_s11.csv ] || nice -n 19 $P -I $W/scripts/52_annbench_score.py $S3/split/heldout.npz --g0 \
  --models $(dirs $E/models ssfilm | tr , ' ') \
  --ens ens_ssfilm=$(dirs $E/models ssfilm) ens_resfilm=$(dirs $S10/models resfilm) \
  --out $E/scores_s11.csv > $E/score.log 2>&1 || echo "FAILED score" >> $E/failed.txt

# 3) export (C vs PyTorch must pass) and ensemble file
for s in $SEEDS; do d=$E/models/ssfilm_s$s
  [ -f $d/chemmanifold_tests.txt ] || nice -n 19 $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
    || { echo "S11 stop: export s$s failed" | tee -a $LOG >> $E/failed.txt; exit 1; }
done
M=$E/ens/ens_ssfilm; mkdir -p $M; cp $E/models/ssfilm_s1000/chemmanifold_tests.txt $M/
{ echo "chemmanifold_ensemble 1"; echo "# ANNBENCH S11 one-net-per-species ensemble (mean of seeds 1000-1003)"
  echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4"
  for s in $SEEDS; do echo "member $E/models/ssfilm_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done
} > $M/chemmanifold_model.txt

# 4) flow gate
s10free
export BENCH_ROOT=$E/bench CHEMLIB=$O/lib_s11
bench() { # tag, bench arguments
  local t=$1; shift; [ -f $E/bench/ens_ssfilm_$t/summary.json ] && return 0; diskok
  taskset -c 0-3 bash $W/openfoam/bench1d/run_bench.sh ens_ssfilm_$t "$@" --model $M > $E/bench/ens_ssfilm_$t.out 2>&1
  echo -e "bench\t$t\t$(cat $E/bench/ens_ssfilm_$t/summary.json 2>/dev/null | tr -d '\n' | cut -c1-300)\t$(date -Is)" >> $PROG; }
gate() { local C=caseB_ab_ens_ssfilm_s11_2ms; [ -f $O/legs/$C/gate.txt ] && return 0; diskok
  taskset -c 4-7 bash $W/openfoam/annbench/run_leg_ab.sh $M $C > $E/logs/$C.runleg 2>&1
  taskset -c 4-7 $P -I $T/leg_gate.py $O/legs/$C > $O/legs/$C/gate.txt 2>&1
  echo -e "leg2ms\tens_ssfilm\t$(tail -1 $O/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $W/openfoam/annbench/cleanleg_ab.sh $C >> $LOG 2>&1; }

# 5) long legs, as S10
legB() { # name model cores
  local C=caseB_ab_$1_10ms; [ -f $L/$C/gate.txt ] && return 0; diskok; echo "legB $C start $(date -Is)" >> $LOG
  taskset -c $3 nice -n 19 bash $D/run_legB_s11.sh $2 $C 0.06 > $E/logs/$C.runleg 2>&1; echo "legB $C rc=$? $(date -Is)" >> $LOG
  taskset -c $3 $P -I $T/leg_gate.py $L/$C > $L/$C/gate.txt 2>&1
  taskset -c $3 $P -I $CW/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  echo -e "legB\t$1\t$(tail -1 $L/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $D/cleanleg_s11.sh $C >> $LOG 2>&1; }
legA() { # name model cores
  local C=caseA25_ab_$1; [ -f $E/long/score_$C.txt ] && return 0; diskok; echo "legA $C start $(date -Is)" >> $LOG
  FIXWALL=1 taskset -c $3 bash $D/run_legA_s11.sh $2 $C 0.325 0.0025 $3 > $E/logs/$C.runleg 2>&1; echo "legA $C rc=$? $(date -Is)" >> $LOG
  taskset -c $3 $P -I $CW/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  taskset -c $3 nice -n 19 bash $D/prepA_s11.sh $C 0.305 0.31 0.315 0.32 0.325 > $E/logs/prepA_$C.log 2>&1
  taskset -c $3 $P -I $T/scoreA.py $R/caseA_arc22_ctrl_fix_ascii $L/${C}_ascii --times 0.305 0.31 0.315 0.32 0.325 \
    --V $R/caseA_diag/0.3075/V --Cx $R/caseA_diag/0.3075/Cx > $E/long/score_$C.txt 2>&1
  echo -e "legA\t$1\t$(tail -1 $L/$C/log.walltime)\t$(date -Is)" >> $PROG
  bash $D/cleanleg_s11.sh $C >> $LOG 2>&1; }
CTRL=$S10/ens/ens_resfilm
( bench p10 --mode premixed --phi 1.0 & bench p07 --mode premixed --phi 0.7 & bench p13 --mode premixed --phi 1.3 &
  bench mix --mode mixlayer & wait; legB ens_resfilm $CTRL 0-3 ) &
( gate; legB ens_ssfilm $M 4-7 ) &
( legA ens_ssfilm $M 8-15; legA ens_resfilm $CTRL 8-15 ) &
wait
echo "S11 done $(date -Is)" >> $LOG
