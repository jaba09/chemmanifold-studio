#!/bin/bash
# E6: re-run of the BASE Case B 10 ms leg (12 Dec 00:31 its decomposePar failed: the coded inlet BC's wmake broke while
# the guard held the unit stopped). Same legB as run_e6.sh; the failed leg dir (own leg, no results) is moved aside.
E=/home/ubuntu/runs/e6
eval "$(sed -n '/^E=/,/^onestep()/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | sed "\$d" | grep -v "driver start")"
set +eu
( legB caseB_base_10ms "" 0-3 ) &
wait
echo "rerun_baseB done $(date -Is)" >> $LOG
