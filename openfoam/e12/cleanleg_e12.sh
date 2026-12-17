#!/bin/bash
# usage: cleanleg_e2f.sh CASE_NAME -> same as covloop tools/cleanleg.sh, for E2 legs under /home/ubuntu/runs/e2/legs:
# E12 copy of openfoam/e8/cleanleg_e8.sh (case root /home/ubuntu/runs/e12/legs).
# removes the leg's field time dirs except the final processor time; keeps anal/, logs, shadowDI, gate.txt.
NAME=${1:?}; L=/home/ubuntu/runs/e12/legs; C=$L/${NAME:?}
[ -d "$C/processor0" ] || exit 0
LAST=$(ls -d "$C"/processor0/[0-9]* 2>/dev/null | xargs -n1 basename | sort -g | tail -1)
n=0
for p in "$C"/processor[0-9]*; do
  for t in "$p"/[0-9]*; do [ -d "$t" ] || continue; [ "$(basename "$t")" = "$LAST" ] && continue; rm -rf -- "$L/${NAME:?}/$(basename "$p")/$(basename "$t")"; n=$((n+1)); done
done
for t in "$C"/[0-9]*; do [ -d "$t" ] || continue; rm -rf -- "$L/${NAME:?}/$(basename "$t")"; n=$((n+1)); done
echo "cleanleg $NAME: removed $n time dirs, kept processor*/$LAST $(date -Is)"
