#!/bin/bash
# ANNBENCH S11 long legs (copy of the S10 script; root s11/long/legs, library lib_s11): copy of openfoam/annbench/cleanleg_ab.sh with root s8/legs.
# usage: cleanleg_ab.sh CASE_NAME -> as openfoam/e2f/cleanleg_e2f.sh, for ANNBENCH legs under /home/ubuntu/runs/annbench/legs:
# removes the leg's field time dirs except the final processor time; keeps anal/, logs, shadowDI, gate.txt.
NAME=${1:?}; L=/home/ubuntu/runs/annbench/s11/long/legs; C=$L/${NAME:?}
[ -d "$C/processor0" ] || exit 0
LAST=$(ls -d "$C"/processor0/[0-9]* 2>/dev/null | xargs -n1 basename | sort -g | tail -1)
n=0
for p in "$C"/processor[0-9]*; do
  for t in "$p"/[0-9]*; do [ -d "$t" ] || continue; [ "$(basename "$t")" = "$LAST" ] && continue; rm -rf -- "$L/${NAME:?}/$(basename "$p")/$(basename "$t")"; n=$((n+1)); done
done
for t in "$C"/[0-9]*; do [ -d "$t" ] || continue; rm -rf -- "$L/${NAME:?}/$(basename "$t")"; n=$((n+1)); done
echo "cleanleg $NAME: removed $n time dirs, kept processor*/$LAST $(date -Is)"
