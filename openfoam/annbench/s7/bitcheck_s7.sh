#!/bin/bash
# S7a: lib4 with noxSubModel absent must give byte-identical fields to lib3 (Case B, 2 ranks, a few steps); then
# lib4 with noxSubModel on runs and its fields differ only through the N species / T.
R=/home/ubuntu/runs/covloop; B=/home/ubuntu/runs/annbench/s7/bitcheck; MOD=/home/ubuntu/runs/annbench/s4/ens/ens_resfilm
END=${END:-0.05012}
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1; set -u
mk() { # name lib noxsub
  local C=$B/$1; rm -rf $C; mkdir -p $C; cp -r $R/caseB_moe_iter3elem/system $R/caseB_moe_iter3elem/constant $C/; cp -r $R/caseB_smoke50/0.05 $C/
  sed -i "s#/home/ubuntu/runs/covloop/iter3/elem/#$MOD/#g" $C/constant/chemistryProperties
  [ "$3" = on ] && sed -i 's/^    maxSubsteps  50;/    maxSubsteps  50;\n    noxSubModel  on;/' $C/constant/chemistryProperties
  sed -i 's/^numberOfSubdomains .*/numberOfSubdomains 2;/; s/n (8 1 1);/n (2 1 1);/' $C/system/decomposeParDict
  cd $C; foamDictionary -entry endTime -set $END system/controlDict >/dev/null; foamDictionary -entry writeInterval -set 20 system/controlDict >/dev/null
  foamDictionary -entry writeControl -set timeStep system/controlDict >/dev/null
  decomposePar -time 0.05 > log.decomposePar 2>&1
  /usr/bin/time -f "%e s" env LD_LIBRARY_PATH=$2:$LD_LIBRARY_PATH /opt/ofb/env/bin/mpirun -np 2 rhoReactingBuoyantLeFoam -parallel > log.solver 2> log.time; echo "$1 rc=$? $(cat log.time | tail -1)"
}
mk off3 /home/ubuntu/runs/annbench/lib3 off
mk off4 /home/ubuntu/runs/annbench/lib4 off
mk on4 /home/ubuntu/runs/annbench/lib4 on
for p in processor0 processor1; do
  t=$(ls -d $B/off3/$p/0.05?* | tail -1 | xargs basename); echo "$p last time $t"
  for f in $B/off3/$p/$t/*; do n=$(basename $f); [ -f $f ] || continue
    cmp -s $f $B/off4/$p/$t/$n && s=same || s=DIFF; cmp -s $f $B/on4/$p/$t/$n && o=same || o=diff; echo "$n off4:$s on4:$o"; done
done
grep -h "NOx sub-model\|self-test" $B/*/log.solver | sort | uniq -c
