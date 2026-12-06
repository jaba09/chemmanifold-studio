#!/bin/bash
# usage: prepA_full.sh CASE_NAME T1 T2 ... -> CASE_NAME_full/<t>: T p Qdot and the 22 species in ASCII
NAME=$1; shift; R=/home/ubuntu/runs/covloop; C=$R/$NAME; O=$R/${NAME}_full
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
TL=$(echo "$@" | tr ' ' ',')
cd $C && reconstructPar -time "$TL" -fields "(T p Qdot $SP)" > log.reconstruct_full 2>&1 || exit 1
mkdir -p $O; cp -r system constant $O/; for t in "$@"; do mkdir -p $O/$t; for f in T p Qdot $SP; do cp $t/$f $O/$t/; done; cp -r $t/uniform $O/$t/; done
cd $O; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
foamFormatConvert -time "$TL" > log.ffc 2>&1
