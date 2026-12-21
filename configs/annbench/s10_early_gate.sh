#!/bin/bash
# ANNBENCH S10: run the C export and the flow gate (bench + Case B 2 ms, identical functions to s10.sh) early for the
# families whose 4 members are already trained, on cores 4-15 while the last members still train. s10.sh later skips
# every unit whose output exists (export: chemmanifold_tests.txt, bench: summary.json, leg: gate.txt). Node is not
# included (its gate depends on the offline rank, decided after scoring).
set -u
O=/home/ubuntu/runs/annbench; E=$O/s10; S3=$O/s3; W=${W:-/home/ubuntu/annbench-eh-wt}; R=/home/ubuntu/runs/covloop
T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
LOG=$E/walltime.log; PROG=$E/progress.tsv
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench CHEMLIB=$O/lib3
echo "S10 early gate start $(date -Is)" >> $LOG
exp() { for s in 1000 1001 1002 1003; do d=$E/models/$1_s$s
  [ -f $d/DONE ] || return 1
  [ -f $d/chemmanifold_tests.txt ] || nice -n 19 $P -I $W/scripts/53_annbench_export.py $d $S3/split/heldout.npz >> $LOG 2>&1 \
    || { echo "EXPORT FAILED $d" >> $LOG; echo "EXPORT $d" >> $E/failed.txt; return 1; }
done; }
eval "$(sed -n '/^mkens() {/,/^  } > \$d\/chemmanifold_model.txt; }/p' $W/configs/annbench/s10.sh)"
eval "$(sed -n '/^diskok() {/p; /^bench() {/,/^  echo -e "bench/p; /^leg() {/,/^  bash \$W\/openfoam\/annbench\/cleanleg_ab.sh/p' $W/configs/annbench/s10.sh)"
post() { local c=$1 n=ens_$2; exp $2 || return 0; mkens $2; local m=$E/ens/$n
  bench $c $n $m p10 --mode premixed --phi 1.0 & bench $c $n $m p07 --mode premixed --phi 0.7 &
  bench $c $n $m p13 --mode premixed --phi 1.3 & bench $c $n $m mix --mode mixlayer & wait
  leg $c $n $m; }
( post 4-7 latent; post 4-7 hetero ) & ( post 8-11 resfilm; post 8-11 deeponet ) & ( post 12-15 latent_eh ) & wait
echo "S10 early gate done $(date -Is)" >> $LOG
