#!/bin/bash
# ANNBENCH S7: copy of s5/run_legB_s5.sh with case root s7/legs, library lib4 and NOXSUB=1 -> noxSubModel on.
# ANNBENCH copy of openfoam/e2f/run_leg_e2f.sh: identical Case B 2 ms leg (4 MPI ranks) except the case root
# /home/ubuntu/runs/annbench/legs, the library (CHEMLIB, default /home/ubuntu/runs/annbench/lib, built from this branch
# with the bench_latent / bench_resfilm archs) and nice 19.
MOD=$1; NAME=$2; END=${3:-0.052}; WI=${4:-0.0001}; R=/home/ubuntu/runs/covloop; L=/home/ubuntu/runs/annbench/s7/legs; C=$L/$NAME
rm -rf $C; mkdir -p $C; cp -r $R/caseB_moe_iter3elem/system $R/caseB_moe_iter3elem/constant $C/; cp -r $R/caseB_smoke50/0.05 $C/
sed -i "s#/home/ubuntu/runs/covloop/iter3/elem/#$MOD/#g" $C/constant/chemistryProperties
[ -n "${NOXSUB:-}" ] && sed -i "s/^    maxSubsteps  50;/    maxSubsteps  50;\n    noxSubModel  on;/" $C/constant/chemistryProperties
sed -i 's/^numberOfSubdomains .*/numberOfSubdomains 4;/; s/n (8 1 1);/n (4 1 1);/' $C/system/decomposeParDict
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
export LD_LIBRARY_PATH=${CHEMLIB:-/home/ubuntu/runs/annbench/lib4}:$LD_LIBRARY_PATH
cd $C; foamDictionary -entry endTime -set $END system/controlDict >/dev/null; foamDictionary -entry writeInterval -set $WI system/controlDict >/dev/null
decomposePar -time 0.05 > log.decomposePar 2>&1
echo "start $(date -Is) $MOD" > log.walltime
nice -n 19 /opt/ofb/env/bin/mpirun -np 4 rhoReactingBuoyantLeFoam -parallel > log.solver 2>&1; rc=$?
echo "end $(date -Is) rc=$rc" >> log.walltime
reconstructPar -fields '(T Qdot)' > log.reconstruct 2>&1
mkdir -p anal; cp -r system constant anal/; for t in $(ls -d 0.05?* 0.06 2>/dev/null); do mkdir -p anal/$t; cp $t/T $t/Qdot anal/$t/; done
cd anal; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
foamDictionary -entry profiling -remove system/controlDict >/dev/null; foamFormatConvert > log.ffc 2>&1
exit $rc
