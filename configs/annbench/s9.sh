#!/bin/bash
# ANNBENCH S9 (LOG 4c34a1f): S8 latent_eh Case A 25 ms leg with noxSubModel on (lib4), cores 0-7, nice 19.
# usage: setsid nohup bash configs/annbench/s9.sh > /home/ubuntu/runs/annbench/s9/driver.out 2>&1 &
O=/home/ubuntu/runs/annbench; E=$O/s9; L=$E/legs; T=/home/ubuntu/runs/covloop/tools; R=/home/ubuntu/runs/covloop
W=${W:-/home/ubuntu/annbench-eh-wt}; D=$W/openfoam/annbench/s9; P=/home/ubuntu/pc_moe_nox/.venv/bin/python
LOG=$E/walltime.log; PROG=$E/progress.tsv; CORES=${CORES:-0-7}
mkdir -p $L $E/logs
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CHEMLIB=$O/lib4
echo "S9 start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
while [ "$(df --output=avail -BG /home | tail -1 | tr -dc 0-9)" -lt 5 ]; do echo "disk < 5 GB, waiting $(date -Is)" >> $LOG; sleep 600; done
C=caseA25_ab_ens_latent_eh_noxsub
if [ ! -f $E/score_$C.txt ]; then
  echo "legA $C start $(date -Is)" >> $LOG
  NOXSUB=1 FIXWALL=1 taskset -c $CORES bash $D/run_legA_s9.sh $O/s6/ens/ens_latent_eh $C 0.325 0.0025 $CORES > $E/logs/$C.runleg 2>&1
  echo "legA $C rc=$? $(date -Is)" >> $LOG
  taskset -c $CORES $P -I /home/ubuntu/covloop-wt/openfoam/covloop/shadow_to_npz.py $L/$C/shadow.npz $L/$C/processor*/shadowDI.csv > $L/$C/shadow.txt 2>&1
  taskset -c $CORES nice -n 19 bash $D/prepA_s9.sh $C 0.305 0.31 0.315 0.32 0.325 > $E/logs/prepA_$C.log 2>&1
  taskset -c $CORES $P -I $T/scoreA.py $R/caseA_arc22_ctrl_fix_ascii $L/${C}_ascii --times 0.305 0.31 0.315 0.32 0.325 \
    --V $R/caseA_diag/0.3075/V --Cx $R/caseA_diag/0.3075/Cx > $E/score_$C.txt 2>&1
  echo -e "legA\tens_latent_eh_noxsub\t$(tail -1 $L/$C/log.walltime)\t$(date -Is)" >> $PROG
  bash $D/cleanleg_s9.sh $C >> $LOG 2>&1
fi
echo "S9 done $(date -Is)" >> $LOG
