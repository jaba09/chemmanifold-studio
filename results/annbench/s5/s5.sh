#!/bin/bash
# ANNBENCH S5 (LOG 725fe57): long legs for ens_resfilm and ens_moe (S4 ensembles, lib2). E9 finished 11:01, all 16
# cores free: Case B 10 ms legs on 0-3 / 4-7 (4 ranks) with the resfilm Case A 25 ms leg on 8-15 (8 ranks, FIXWALL);
# the moe Case A leg on 0-7 after both Case B legs. Scripts: copies of run_leg_ab.sh / covloop tools run_legA.sh,
# prepA.sh with case root s5/legs and lib2 (diffs: only paths, library, nice 19). Scoring as COVLOOP ablation 7.
O=/home/ubuntu/runs/annbench; E=$O/s5; L=$E/legs; T=/home/ubuntu/runs/covloop/tools; R=/home/ubuntu/runs/covloop
P=/home/ubuntu/pc_moe_nox/.venv/bin/python; LOG=$E/walltime.log; PROG=$E/progress.tsv
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CHEMLIB=$O/lib2
echo "S5 start $(date -Is) $(cd /home/ubuntu/annbench-wt; git rev-parse --short HEAD)" >> $LOG
legB() { # name cores
  local C=caseB_ab_$1_10ms; bash $T/diskguard.sh $LOG 3; echo "legB $C start $(date -Is)" >> $LOG
  taskset -c $2 nice -n 19 bash $E/run_legB_s5.sh $O/s4/ens/$1 $C 0.06 > $E/logs/$C.runleg 2>&1; echo "legB $C rc=$? $(date -Is)" >> $LOG
  taskset -c $2 $P -I $T/leg_gate.py $L/$C > $L/$C/gate.txt 2>&1
  taskset -c $2 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  echo -e "legB\t$1\t$(tail -1 $L/$C/gate.txt)\t$(date -Is)" >> $PROG; }
legA() { # name cores
  local C=caseA25_ab_$1; bash $T/diskguard.sh $LOG 3; echo "legA $C start $(date -Is)" >> $LOG
  FIXWALL=1 taskset -c $2 bash $E/run_legA_s5.sh $O/s4/ens/$1 $C 0.325 0.0025 $2 > $E/logs/$C.runleg 2>&1; echo "legA $C rc=$? $(date -Is)" >> $LOG
  taskset -c $2 $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  taskset -c $2 nice -n 19 bash $E/prepA_s5.sh $C 0.305 0.31 0.315 0.32 0.325 > $E/logs/prepA_$C.log 2>&1
  taskset -c $2 $P -I $T/scoreA.py $R/caseA_arc22_ctrl_fix_ascii $L/${C}_ascii --times 0.305 0.31 0.315 0.32 0.325 \
    --V $R/caseA_diag/0.3075/V --Cx $R/caseA_diag/0.3075/Cx > $E/score_$C.txt 2>&1
  echo -e "legA\t$1\t$(tail -1 $L/$C/log.walltime)\t$(date -Is)" >> $PROG; }
( legB ens_resfilm 0-3 ) & b1=$!; sleep 2
( legB ens_moe 4-7 ) & b2=$!; sleep 2
( legA ens_resfilm 8-15 ) & a1=$!
wait $b1 $b2
legA ens_moe 0-7
wait $a1
echo "S5 done $(date -Is)" >> $LOG
