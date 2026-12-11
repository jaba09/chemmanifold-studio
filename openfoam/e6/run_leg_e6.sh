#!/bin/bash
# E6 leg (docs/experiments/LOG.md section "E6"). usage:
#   run_leg_e6.sh B|A MODEL_DIR NAME END WRITE_INTERVAL CORES [NOX_ENSEMBLE_FILE] [FULL_TIMES]
# B: Case B from the 50 ms ARC22 field (as openfoam/e2/run_leg_e2.sh: covloop caseB_moe_iter3elem setup, 4 ranks)
# A: Case A 25 ms from the ARC22 flame at 0.3 s with FIXWALL (as covloop tools/run_legA.sh, 8 ranks)
# BASE and E6 legs differ ONLY in the userChemStepCoeffs entry `noxModel` (NOX_ENSEMBLE_FILE); both use the plug-in
# built from this branch in /home/ubuntu/runs/e6/lib (with noxModel absent its step is bit-identical to the old build,
# scripts/44_e6_nox.py parity). After the run: anal/ (T Qdot at every save, B only), NAME_full/<t> (T p Qdot + 22
# species + uniform, ASCII) at FULL_TIMES (space-separated), shadow.npz, then the leg's intermediate times are
# removed (keeps the last processor time = restart point), as tools/cleanleg.sh.
KIND=$1; MOD=$2; NAME=$3; END=$4; WI=$5; CORES=$6; NOX=${7:-}; FULL=${8:-}
R=/home/ubuntu/runs/covloop; L=/home/ubuntu/runs/e6/legs; C=$L/$NAME; W=$(cd "$(dirname "$0")/../.." && pwd)
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
rm -rf $C; mkdir -p $C
if [ $KIND = B ]; then
  NP=4
  cp -r $R/caseB_moe_iter3elem/system $R/caseB_moe_iter3elem/constant $C/; cp -r $R/caseB_smoke50/0.05 $C/
  sed -i "s#/home/ubuntu/runs/covloop/iter3/elem/#$MOD/#g" $C/constant/chemistryProperties
  sed -i 's/^numberOfSubdomains .*/numberOfSubdomains 4;/; s/n (8 1 1);/n (4 1 1);/' $C/system/decomposeParDict
else
  NP=8; S=/opt/ofb/runs/arc22/flame_ext
  cp -r $S/system $S/constant $S/chemkin $C/
  for p in $S/processor*; do mkdir -p $C/$(basename $p); cp -r $p/constant $p/0.3 $C/$(basename $p)/; done
  cat > $C/constant/chemistryProperties <<EOC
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
    shadowEvery  10;
    shadowPerBin 3;
}
EOC
fi
if [ -n "$NOX" ]; then
  sed -i "s#^\(\s*model\s.*\)#\1\n    noxModel     \"$NOX\";#" $C/constant/chemistryProperties
  grep -q "noxModel" $C/constant/chemistryProperties || exit 4
fi
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
export LD_LIBRARY_PATH=${E6LIB:-/home/ubuntu/runs/e6/lib}:$LD_LIBRARY_PATH
cd $C
foamDictionary -entry endTime -set $END system/controlDict >/dev/null; foamDictionary -entry writeInterval -set $WI system/controlDict >/dev/null
if [ $KIND = B ]; then
  decomposePar -time 0.05 > log.decomposePar 2>&1
else
  foamDictionary -entry startFrom -set latestTime system/controlDict >/dev/null
  foamDictionary -entry functions/tauCellHistogram -remove system/controlDict >/dev/null
  foamDictionary -entry libs -set "( userChemStep )" system/controlDict >/dev/null
  cat > system/changeDictionaryDict <<EOD
FoamFile { version 2; format ascii; class dictionary; object changeDictionaryDict; }
T { boundaryField { outlet-lab-026 { type fixedValue; } } }
EOD
  /opt/ofb/env/bin/mpirun -np 8 changeDictionary -parallel -time 0.3 > log.changeDictionary 2>&1 || exit 3
fi
echo "start $(date -Is) kind $KIND model $MOD nox ${NOX:-none} cores $CORES" > log.walltime
# in-run pruning of this leg's own saves (disk): keep the FULL times, every 1 ms for Case B (front/HRR series), the
# start time and the two newest saves (restart point / save being written); everything else is removed while it runs
KEEPT=" $FULL 0.05 0.3 "; [ $KIND = B ] && KEEPT="$KEEPT $(seq -f '%g' 0.051 0.001 0.06 | tr '\n' ' ') "
prune() { for p in processor[0-9]*; do
    local ts=$(ls -d $p/[0-9]* 2>/dev/null | xargs -n1 basename | sort -g); local newest=$(echo "$ts" | tail -2)
    for t in $ts; do case "$KEEPT" in *" $t "*) continue;; esac; echo "$newest" | grep -qx "$t" && continue
      rm -rf -- "$L/${NAME:?}/$p/$t"; done; done; }
taskset -c $CORES nice -n 10 /opt/ofb/env/bin/mpirun -np $NP rhoReactingBuoyantLeFoam -parallel > log.solver 2>&1 &
SOLVER=$!; while kill -0 $SOLVER 2>/dev/null; do sleep 60; prune; done; wait $SOLVER; rc=$?
echo "end $(date -Is) rc=$rc" >> log.walltime
grep -m3 "NOx override\|userChemStep: ensemble" log.solver >> log.walltime
if [ $KIND = B ]; then
  taskset -c $CORES reconstructPar -fields '(T Qdot)' > log.reconstruct 2>&1
  mkdir -p anal; cp -r system constant anal/; for t in $(ls -d 0.05?* 0.06* 2>/dev/null); do mkdir -p anal/$t; cp $t/T $t/Qdot anal/$t/; done
  (cd anal; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
   foamDictionary -entry profiling -remove system/controlDict >/dev/null; foamFormatConvert > log.ffc 2>&1)
fi
if [ -n "$FULL" ]; then
  O=$L/${NAME}_full; TL=$(echo $FULL | tr ' ' ',')
  taskset -c $CORES reconstructPar -time "$TL" -fields "(T p Qdot $SP)" > log.reconstruct_full 2>&1
  rm -rf $O; mkdir -p $O; cp -r system constant $O/
  for t in $FULL; do [ -d $t ] || continue; mkdir -p $O/$t; for f in T p Qdot $SP; do cp $t/$f $O/$t/; done; cp -r $t/uniform $O/$t/; done
  (cd $O; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
   foamDictionary -entry profiling -remove system/controlDict >/dev/null 2>&1; foamFormatConvert -time "$TL" > log.ffc 2>&1)
fi
/home/ubuntu/pc_moe_nox/.venv/bin/python -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $C/shadow.npz $C/processor*/shadowDI.csv > $C/shadow.txt 2>&1
# own intermediate times only (tools/cleanleg.sh logic, for this leg directory)
LAST=$(ls -d processor0/[0-9]* 2>/dev/null | xargs -n1 basename | sort -g | tail -1); n=0
for p in processor[0-9]*; do for t in $p/[0-9]*; do [ -d "$t" ] || continue; [ "$(basename $t)" = "$LAST" ] && continue; rm -rf -- "$L/${NAME:?}/$t"; n=$((n+1)); done; done
for t in [0-9]*; do [ -d "$t" ] || continue; rm -rf -- "$L/${NAME:?}/$t"; n=$((n+1)); done
echo "cleaned: removed $n time dirs, kept processor*/$LAST $(date -Is)" >> log.walltime
exit $rc
