#!/bin/bash
# ANNBENCH S11 long legs (copy of the S10 script; root s11/long/legs, library lib_s11): copy of s5/prepA_s5.sh with case root s8/legs and library lib3.
# usage: prepA.sh CASE_NAME T1 T2 ... -> CASE_NAME_ascii/<t> with T Qdot OH CO NO NO2 in ASCII (case left unchanged otherwise)
NAME=$1; shift; R=/home/ubuntu/runs/annbench/s11/long/legs; C=$R/$NAME; O=$R/${NAME}_ascii
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
export LD_LIBRARY_PATH=/home/ubuntu/runs/annbench/lib_s11:$LD_LIBRARY_PATH
TL=$(echo "$@" | tr ' ' ',')
cd $C && reconstructPar -time "$TL" -fields '(T Qdot OH CO NO NO2)' > log.reconstruct_score 2>&1 || exit 1
mkdir -p $O; cp -r system constant $O/; for t in "$@"; do mkdir -p $O/$t; cp $t/T $t/Qdot $t/OH $t/CO $t/NO $t/NO2 $O/$t/; done
cd $O; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null; foamDictionary -entry functions -remove system/controlDict >/dev/null
foamFormatConvert -time "$TL" > log.ffc 2>&1
