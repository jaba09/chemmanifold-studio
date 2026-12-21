#!/bin/bash
# ANNBENCH S10: export + flow gate (bench + Case B 2 ms) for ONE family on one core block, with the s10.sh functions.
# usage: bash configs/annbench/s10_gate_one.sh FAMILY CORES
set -u
F=$1; C=$2
O=/home/ubuntu/runs/annbench; E=$O/s10; S3=$O/s3; W=${W:-/home/ubuntu/annbench-eh-wt}; R=/home/ubuntu/runs/covloop
T=$R/tools; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
LOG=$E/walltime.log; PROG=$E/progress.tsv
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BENCH_ROOT=$E/bench CHEMLIB=$O/lib3
echo "S10 gate $F on $C start $(date -Is)" >> $LOG
eval "$(sed -n '/^exp() {/,/^done; }/p; /^post() {/,/^  leg \$c \$n \$m; }/p' $W/configs/annbench/s10_early_gate.sh)"
eval "$(sed -n '/^mkens() {/,/^  } > \$d\/chemmanifold_model.txt; }/p' $W/configs/annbench/s10.sh)"
eval "$(sed -n '/^diskok() {/p; /^bench() {/,/^  echo -e "bench/p; /^leg() {/,/^  bash \$W\/openfoam\/annbench\/cleanleg_ab.sh/p' $W/configs/annbench/s10.sh)"
post $C $F
echo "S10 gate $F done $(date -Is)" >> $LOG
