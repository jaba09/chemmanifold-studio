#!/bin/bash
# ANN benchmark stage S4 (CFD check of the S3 ensembles), frozen before any S4 run (LOG "ANNBENCH").
# usage: setsid nohup bash configs/annbench/s4.sh > /home/ubuntu/runs/annbench/s4/driver.out 2>&1 &
# 1) export the S3 latent and resfilm members to the C core (scripts/53, parity vs PyTorch < 1e-10 or no file);
# 2) ensembles (blend mean of 4 members): ens_latent, ens_resfilm, ens_moe (S3 MoE members, recipe reference);
# 3) per ensemble, in its own 4-core block: 2 ms Case B leg (openfoam/annbench/run_leg_ab.sh, 4 ranks) + leg_gate,
#    then the 1D bench: premixed phi 0.7, 1.0, 1.3 and the mixing layer (openfoam/bench1d/run_bench.sh).
#    Fail rule (pre-registered, E1-a convention): Case B front shift > 1 mm or HRR ratio at 2 ms < 0.5.
# Library: /home/ubuntu/runs/annbench/lib (userChemStep of this branch; build: see openfoam/annbench/README.md).
set -u
O=/home/ubuntu/runs/annbench; S3=$O/s3; E=$O/s4; W=/home/ubuntu/annbench-wt; T=/home/ubuntu/runs/covloop/tools
P=/home/ubuntu/pc_moe_nox/.venv/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench CHEMLIB=$O/lib
mkdir -p $E/ens $E/bench $E/logs $O/legs
LOG=$E/walltime.log; PROG=$E/progress.tsv
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
echo "S4 start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
for f in latent resfilm; do for s in 1000 1001 1002 1003; do
  d=$S3/models/${f}_s$s
  [ -f $d/chemmanifold_tests.txt ] || $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
    || { echo "EXPORT FAILED $d" >> $LOG; exit 1; }
done; done
mkens() { # name family
  local d=$E/ens/$1; mkdir -p $d; [ -f $d/chemmanifold_model.txt ] && return 0
  cp $S3/models/$2_s1000/chemmanifold_tests.txt $d/
  { echo "chemmanifold_ensemble 1"; echo "# ANNBENCH S4 ensemble $1 (mean of $2 seeds 1000-1003)"; echo "blend mean"
    echo "n_species 22"; echo "species $SP"; echo "members 4"
    for s in 1000 1001 1002 1003; do echo "member $S3/models/$2_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done
  } > $d/chemmanifold_model.txt; }
mkens ens_latent latent; mkens ens_resfilm resfilm; mkens ens_moe moe
leg() { # cores name model_dir
  local C=caseB_ab_$2_2ms; [ -f $O/legs/$C/gate.txt ] && return 0
  if ! grep -q "^end" $O/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3
    taskset -c $1 bash $W/openfoam/annbench/run_leg_ab.sh $3 $C > $E/logs/$C.runleg 2>&1
  fi
  taskset -c $1 $P -I $T/leg_gate.py $O/legs/$C > $O/legs/$C/gate.txt 2>&1
  echo -e "leg\t$2\t$(tail -1 $O/legs/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $W/openfoam/annbench/cleanleg_ab.sh $C >> $LOG 2>&1 || true; }
bench() { # cores name model_dir tag args...
  local c=$1 n=$2 m=$3 t=$4; shift 4
  [ -f $E/bench/${n}_$t/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $c bash $W/openfoam/bench1d/run_bench.sh ${n}_$t "$@" --model $m > $E/bench/${n}_$t.out 2>&1
  echo -e "bench\t$n\t$t\t$(cat $E/bench/${n}_$t/summary.json 2>/dev/null | tr -d '\n' | cut -c1-300)\t$(date -Is)" >> $PROG; }
post() { # cores name
  local m=$E/ens/$2
  leg $1 $2 $m
  bench $1 $2 $m p10 --mode premixed --phi 1.0 & bench $1 $2 $m p07 --mode premixed --phi 0.7 &
  bench $1 $2 $m p13 --mode premixed --phi 1.3 & bench $1 $2 $m mix --mode mixlayer & wait; }
post 0-3 ens_latent & post 4-7 ens_resfilm & post 8-11 ens_moe & wait
echo "S4 done $(date -Is)" >> $LOG
