#!/bin/bash
# E9 driver (docs/experiments/LOG.md section "E9", pre-registered 2bd41cd): E2f converged ensemble c0123, long legs
# with exactly the E6 BASE numerics/scripts (openfoam/e6/run_leg_e6.sh, noxModel off): Case B 0.05 -> 0.06 s (4 ranks)
# and Case A 25 ms FIXWALL (8 ranks), NO budgets (scripts/34) on the legs' own fields and one-step on the ARC22
# reference fields. Same functions as run_e6.sh; only the model (BASE -> c0123, BM -> c0..c3) and the Case A save
# list (every 2.5 ms from 0.305 s, for the per-time hot |dT| and the 15-25 ms slope) differ. Restartable.
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
BASE=/home/ubuntu/runs/e2f/ens/c0123; BM=$(echo /home/ubuntu/runs/e2f/models/c{0,1,2,3} | tr ' ' ',')
echo "E9 driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) model $BASE" >> $LOG
legA9() { # as legA, with saves every 2.5 ms kept
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $2 "" "0.305 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
( legB caseB_e9_10ms "" 0-3 ) & sleep 2
( legA9 caseA25_e9 8-15 ) & sleep 2
( onestep e9 "" ) &
wait
echo "E9 driver done $(date -Is)" >> $LOG
