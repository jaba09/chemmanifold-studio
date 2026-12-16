#!/bin/bash
# E11 driver (docs/experiments/LOG.md section "E11 mixed-architecture ensemble", pre-registered 437d36e).
# = openfoam/e9/run_e9.sh with only the model and the library changed: the mixed blend-mean ensembles
#   M4a = E2f c0, c1 + ANNBENCH S3 resfilm seeds 1000, 1001 (/home/ubuntu/runs/e11/ens/M4a)
#   M4b = E2f c2, c3 + resfilm seeds 1002, 1003               (/home/ubuntu/runs/e11/ens/M4b)
# (openfoam/e11/make_mixed.py) and the plug-in of this branch (chemmanifold_core.c with the ANNBENCH bench_resfilm
# arch) built into /home/ubuntu/runs/e11/lib (E6LIB / CHEMLIB). Legs exactly as E9 (openfoam/e6/run_leg_e6.sh,
# noxModel off): Case B 0.05 -> 0.06 s (4 ranks) and Case A 25 ms FIXWALL (8 ranks, saves every 2.5 ms), NO budgets
# on the legs' own fields and one-step on the ARC22 reference fields (scripts/34; a resfilm member is loaded as
# chemmanifold.annbench.BenchSurrogate), plus the 1D bench premixed phi 1.0 at COVLOOP numerics
# (openfoam/e2f/run_bench_keep.sh) for M4a, M4b, the resfilm singles f0..f3 and, as a library control, E2f c0123.
# Units (oldest first get cores; M4a before M4b): M4a Case A, M4a Case B, M4a bench chain, M4b Case A, M4b Case B,
# M4b bench chain. Run under openfoam/e11/cpuguard.py --keep none (idle cores only). Restartable. Start with
#   setsid nohup nice -n 19 bash openfoam/e11/run_e11.sh > /home/ubuntu/runs/e11/logs/driver.out 2>&1 &
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
X=/home/ubuntu/runs/e11; LOG=$X/logs/e11.walltime; PROG=$X/progress.tsv
export E6LIB=$X/lib CHEMLIB=$X/lib BENCH_ROOT=$X/bench
F=/home/ubuntu/runs/annbench/s3/models; CM=/home/ubuntu/runs/e2f/models
declare -A MEM=([e11a]="$CM/c0,$CM/c1,$F/resfilm_s1000,$F/resfilm_s1001" [e11b]="$CM/c2,$CM/c3,$F/resfilm_s1002,$F/resfilm_s1003")
declare -A ENS=([e11a]=$X/ens/M4a [e11b]=$X/ens/M4b)
mkdir -p $X/logs $X/bench
echo "E11 driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) lib $E6LIB" >> $LOG
for k in e11a e11b; do grep -q "selftest passed" $X/logs/make_${ENS[$k]##*/}.log || { echo "${ENS[$k]} not verified, stop" >> $LOG; exit 1; }; done
legA9() { # as legA of run_e6.sh, with saves every 2.5 ms kept (= openfoam/e9/run_e9.sh)
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $2 "" "0.305 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
bench() { # cores name model_dir  (as run_e10b.sh)
  [ -f $X/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $X/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$X/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
for k in e11a e11b; do
  ( BASE=${ENS[$k]}; BM=${MEM[$k]}; legA9 caseA25_$k 8-15 ) & sleep 2
  ( BASE=${ENS[$k]}; BM=${MEM[$k]}; legB caseB_${k}_10ms "" 0-3 ) & sleep 2
  ( BASE=${ENS[$k]}; BM=${MEM[$k]}
    bench 4-7 ${ENS[$k]##*/} ${ENS[$k]}
    if [ $k = e11a ]; then bench 4-7 f0 $F/resfilm_s1000; bench 4-7 f1 $F/resfilm_s1001; bench 4-7 c0123_ctrl /home/ubuntu/runs/e2f/ens/c0123
    else bench 4-7 f2 $F/resfilm_s1002; bench 4-7 f3 $F/resfilm_s1003; fi
    onestep $k "" ) & sleep 2
done
wait
echo "E11 driver done $(date -Is)" >> $LOG
