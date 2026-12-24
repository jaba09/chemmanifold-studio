#!/bin/bash
# ANNBENCH S7: copy of s5/run_legA_s5.sh with case root s7/legs, library lib4 and NOXSUB=1 -> noxSubModel on.
# ANNBENCH S9: copy of openfoam/annbench/s7/run_legA_s7.sh with case root s9/legs (lib4, NOXSUB=1 -> noxSubModel on).
# usage: run_legA.sh MODEL_DIR|arc22 CASE_NAME END_TIME WRITE_INTERVAL CORES
# Case A leg from the converged ARC22 DI flame (/opt/ofb/runs/arc22/flame_ext, 0.3 s, 8 ranks, fvDOM) with the same
# numerics. MODEL_DIR: chemistry -> userChemStep (MoE / ensemble file MODEL_DIR/chemmanifold_model.txt, T_freeze 450,
# pure surrogate, shadow DI every 10 steps, 3 cells per bin); "arc22": the ARC22 DI control leg (unchanged chemistry).
MOD=$1; NAME=$2; END=$3; WI=$4; CORES=$5; R=/home/ubuntu/runs/annbench/s9/legs; C=$R/$NAME; S=/opt/ofb/runs/arc22/flame_ext
rm -rf $C; mkdir -p $C; cp -r $S/system $S/constant $S/chemkin $C/
for p in $S/processor*; do mkdir -p $C/$(basename $p); cp -r $p/constant $p/0.3 $C/$(basename $p)/; done
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
export LD_LIBRARY_PATH=${CHEMLIB:-/home/ubuntu/runs/annbench/lib4}:$LD_LIBRARY_PATH
cd $C
foamDictionary -entry endTime -set $END system/controlDict >/dev/null
foamDictionary -entry writeInterval -set $WI system/controlDict >/dev/null
foamDictionary -entry startFrom -set latestTime system/controlDict >/dev/null
foamDictionary -entry functions/tauCellHistogram -remove system/controlDict >/dev/null   # diagnostics only (tau_c histogram from the ARC chemistry model)
if [ "$MOD" != arc22 ]; then
  foamDictionary -entry libs -set "( userChemStep )" system/controlDict >/dev/null
  cat > constant/chemistryProperties <<EOC
FoamFile { version 2; format ascii; class dictionary; location "constant"; object chemistryProperties; }

chemistryType { solver userChemStep; method standard; }
chemistry           on;
initialChemicalTimeStep 1e-07;
odeCoeffs { solver Rosenbrock34; absTol 1e-9; relTol 1e-4; }   // required by userChemStep; not used (no fallback)
userChemStepCoeffs
{
    model        "$MOD/chemmanifold_model.txt";
    tests        "$MOD/chemmanifold_tests.txt";
    T_freeze     450;
    maxSubsteps  50;
    oodAction    0;
    checkOOD     true;
    oodFallback  false;
    reportCalls  0;
    shadowEvery  ${SHADOW:-10};
    shadowPerBin 3;${NOXSUB:+
    noxSubModel  on;}
}
EOC
fi
if [ -n "${FIXWALL:-}" ]; then   # freeze the lab-outlet wall T at its 0.3 s face values (as ARC22 remedies ii-c/ii-d on the pot)
  cat > system/changeDictionaryDict <<EOD
FoamFile { version 2; format ascii; class dictionary; object changeDictionaryDict; }
T { boundaryField { outlet-lab-026 { type fixedValue; } } }
EOD
  /opt/ofb/env/bin/mpirun -np 8 changeDictionary -parallel -time 0.3 > log.changeDictionary 2>&1 || exit 3
fi
if [ -n "${QRRELAX:-}" ]; then   # damp the radiative wall balance of the lab-outlet wall (restart instability, 2026-12-05)
  cat > system/changeDictionaryDict <<EOD
FoamFile { version 2; format ascii; class dictionary; object changeDictionaryDict; }
T { boundaryField { outlet-lab-026 { qrRelaxation $QRRELAX; } } }
EOD
  /opt/ofb/env/bin/mpirun -np 8 changeDictionary -parallel -time 0.3 > log.changeDictionary 2>&1 || exit 3
fi
echo "start $(date -Is) $MOD qrRelaxation(outlet-lab-026)=${QRRELAX:-1} fixwall=${FIXWALL:-0}" > log.walltime
taskset -c $CORES nice -n 19 /opt/ofb/env/bin/mpirun -np 8 rhoReactingBuoyantLeFoam -parallel > log.solver 2>&1; rc=$?
echo "end $(date -Is) rc=$rc" >> log.walltime
exit $rc
