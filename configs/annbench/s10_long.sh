#!/bin/bash
# ANNBENCH S10 step 3, long legs of the top 3 converged ensembles by the pre-registered flow rank (deeponet,
# resfilm_eh, latent_eh), exactly as S5/S8: Case B 10 ms (4 ranks) and Case A 25 ms (8 ranks, FIXWALL), library lib3
# (S10 build). Scripts openfoam/annbench/s10/*_s10.sh = S8 copies with root s10/long/legs. Resumable per leg.
# usage: setsid nohup bash configs/annbench/s10_long.sh > /home/ubuntu/runs/annbench/s10/long/driver.out 2>&1 &
O=/home/ubuntu/runs/annbench; E=$O/s10/long; L=$E/legs; T=/home/ubuntu/runs/covloop/tools; R=/home/ubuntu/runs/covloop
W=${W:-/home/ubuntu/annbench-eh-wt}; D=$W/openfoam/annbench/s10; M=$O/s10/ens
P=/home/ubuntu/pc_moe_nox/.venv/bin/python; LOG=$E/walltime.log; PROG=$E/progress.tsv
mkdir -p $L $E/logs
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CHEMLIB=$O/lib3
echo "S10 long start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
diskok() { while [ "$(df --output=avail -BG /home | tail -1 | tr -dc 0-9)" -lt 5 ]; do
  echo "disk < 5 GB, waiting $(date -Is)" >> $LOG; sleep 600; done; }
legB() { # name cores
  local C=caseB_ab_$1_10ms; [ -f $L/$C/gate.txt ] && return 0
  diskok; echo "legB $C start $(date -Is)" >> $LOG
  taskset -c $2 nice -n 19 bash $D/run_legB_s10.sh $M/$1 $C 0.06 > $E/logs/$C.runleg 2>&1; echo "legB $C rc=$? $(date -Is)" >> $LOG
  taskset -c $2 $P -I $T/leg_gate.py $L/$C > $L/$C/gate.txt 2>&1
  taskset -c $2 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  echo -e "legB\t$1\t$(tail -1 $L/$C/gate.txt)\t$(date -Is)" >> $PROG
  bash $D/cleanleg_s10.sh $C >> $LOG 2>&1; }
legA() { # name cores
  local C=caseA25_ab_$1; [ -f $E/score_$C.txt ] && return 0
  diskok; echo "legA $C start $(date -Is)" >> $LOG
  FIXWALL=1 taskset -c $2 bash $D/run_legA_s10.sh $M/$1 $C 0.325 0.0025 $2 > $E/logs/$C.runleg 2>&1; echo "legA $C rc=$? $(date -Is)" >> $LOG
  taskset -c $2 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  taskset -c $2 nice -n 19 bash $D/prepA_s10.sh $C 0.305 0.31 0.315 0.32 0.325 > $E/logs/prepA_$C.log 2>&1
  taskset -c $2 $P -I $T/scoreA.py $R/caseA_arc22_ctrl_fix_ascii $L/${C}_ascii --times 0.305 0.31 0.315 0.32 0.325 \
    --V $R/caseA_diag/0.3075/V --Cx $R/caseA_diag/0.3075/Cx > $E/score_$C.txt 2>&1
  echo -e "legA\t$1\t$(tail -1 $L/$C/log.walltime)\t$(date -Is)" >> $PROG
  bash $D/cleanleg_s10.sh $C >> $LOG 2>&1; }
# top 3 by the pre-registered flow rank: deeponet (0.05 mm), resfilm_eh (0.10 mm, 5.4 %), latent_eh (0.10 mm, 16.8 %)
( legB ens_deeponet 0-3 ) & b1=$!; sleep 2
( legB ens_resfilm_eh 4-7 ) & b2=$!; sleep 2
( legA ens_deeponet 8-15; legB ens_latent_eh 8-11 ) & l2=$!
wait $b1 $b2
legA ens_resfilm_eh 0-7
legA ens_latent_eh 0-7
wait $l2
echo "S10 long done $(date -Is)" >> $LOG
