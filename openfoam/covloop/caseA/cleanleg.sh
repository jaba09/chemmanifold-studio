#!/bin/bash
# usage: cleanleg.sh CASE_NAME -> after scoring/NO-budget prep: delete the leg's field time directories except the final
# processor time (restart point). Keeps constant/, system/, logs, postProcessing/, shadowDI.csv*, shadow.*, gate.txt,
# anal/ and every *_ascii/*_full/nobudget copy (outside the case dir). Case-level reconstructed times are copies: removed.
NAME=${1:?}; C=/home/ubuntu/runs/covloop/${NAME:?}
[ -d "$C/processor0" ] || exit 0
LAST=$(ls -d "$C"/processor0/[0-9]* 2>/dev/null | xargs -n1 basename | sort -g | tail -1)
n=0
for p in "$C"/processor[0-9]*; do
  for t in "$p"/[0-9]*; do [ -d "$t" ] || continue; [ "$(basename "$t")" = "$LAST" ] && continue; rm -rf -- "/home/ubuntu/runs/covloop/${NAME:?}/$(basename "$p")/$(basename "$t")"; n=$((n+1)); done
done
for t in "$C"/[0-9]*; do [ -d "$t" ] || continue; rm -rf -- "/home/ubuntu/runs/covloop/${NAME:?}/$(basename "$t")"; n=$((n+1)); done
echo "cleanleg $NAME: removed $n time dirs, kept processor*/$LAST $(date -Is)"
