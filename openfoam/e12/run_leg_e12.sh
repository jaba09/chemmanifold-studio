#!/bin/bash
# usage: run_leg_e2f.sh MODEL_DIR CASE_NAME [END_TIME=0.052] [WRITE_INTERVAL=1e-4]
# E2 copy of /home/ubuntu/runs/covloop/tools/run_leg.sh (Case B leg from the 50 ms ARC22 field, shadow DI, T/Qdot to
# E2f copy of openfoam/e2/run_leg_e2.sh: identical except the case root /home/ubuntu/runs/e8/legs.
# E12 copy of openfoam/e8/run_leg_e8.sh: identical except the case root /home/ubuntu/runs/e12/legs.
# ASCII in anal/), but cases under /home/ubuntu/runs/e2/legs and 4 MPI ranks (simple (4 1 1)) for the 4-core cap.
MOD=$1; NAME=$2; END=${3:-0.052}; WI=${4:-0.0001}; R=/home/ubuntu/runs/covloop; L=/home/ubuntu/runs/e12/legs; C=$L/$NAME
rm -rf $C; mkdir -p $C; cp -r $R/caseB_moe_iter3elem/system $R/caseB_moe_iter3elem/constant $C/; cp -r $R/caseB_smoke50/0.05 $C/
sed -i "s#/home/ubuntu/runs/covloop/iter3/elem/#$MOD/#g" $C/constant/chemistryProperties
sed -i 's/^numberOfSubdomains .*/numberOfSubdomains 4;/; s/n (8 1 1);/n (4 1 1);/' $C/system/decomposeParDict
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
export LD_LIBRARY_PATH=$R/lib:$LD_LIBRARY_PATH
cd $C; foamDictionary -entry endTime -set $END system/controlDict >/dev/null; foamDictionary -entry writeInterval -set $WI system/controlDict >/dev/null
decomposePar -time 0.05 > log.decomposePar 2>&1
echo "start $(date -Is) $MOD" > log.walltime
nice -n 10 /opt/ofb/env/bin/mpirun -np 4 rhoReactingBuoyantLeFoam -parallel > log.solver 2>&1; rc=$?
echo "end $(date -Is) rc=$rc" >> log.walltime
reconstructPar -fields '(T Qdot)' > log.reconstruct 2>&1
mkdir -p anal; cp -r system constant anal/; for t in $(ls -d 0.05?* 0.06 2>/dev/null); do mkdir -p anal/$t; cp $t/T $t/Qdot anal/$t/; done
cd anal; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
foamDictionary -entry profiling -remove system/controlDict >/dev/null; foamFormatConvert > log.ffc 2>&1
exit $rc
