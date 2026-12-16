#!/bin/bash
# E11b driver (docs/experiments/LOG.md section "E11b 8-member mixed ensemble", pre-registered 4a58032).
# = openfoam/e11/run_e11.sh with only the model changed: M8 = blend mean of E2f c0..c3 + ANNBENCH S3 resfilm seeds
# 1000..1003 (/home/ubuntu/runs/e11/ens/M8, openfoam/e11/make_mixed.py, member 0 = c0), same lib /home/ubuntu/runs/e11/lib.
# Units: Case A 25 ms FIXWALL (8 ranks, 8-15, saves every 2.5 ms); Case B 0.05 -> 0.06 s (4 ranks), started only once
# a 4-core block has been idle for 2 min (openfoam/e11/rerun_caseB.sh logic: decomposePar segfaults if the guard
# SIGSTOPs it), up to 3 tries; bench premixed phi 1.0 + one-step NO on the ARC22 reference fields (4-7).
# Label e11m8. Run under openfoam/e11/cpuguard.py --keep none (idle cores only). Restartable. Start with
#   setsid nohup nice -n 19 bash openfoam/e11/run_e11b.sh > /home/ubuntu/runs/e11/logs/driver_e11b.out 2>&1 &
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
X=/home/ubuntu/runs/e11; LOG=$X/logs/e11b.walltime; PROG=$X/progress_e11b.tsv; FL=$X/failed_legs_e11b
export E6LIB=$X/lib CHEMLIB=$X/lib BENCH_ROOT=$X/bench
F=/home/ubuntu/runs/annbench/s3/models; CM=/home/ubuntu/runs/e2f/models
BASE=$X/ens/M8; BM="$CM/c0,$CM/c1,$CM/c2,$CM/c3,$F/resfilm_s1000,$F/resfilm_s1001,$F/resfilm_s1002,$F/resfilm_s1003"
mkdir -p $X/logs $X/bench
echo "E11b driver start $(date -Is) $(cd $W; git rev-parse --short HEAD) lib $E6LIB" >> $LOG
grep -q "selftest passed" $X/logs/make_M8.log || { echo "$BASE not verified, stop" >> $LOG; exit 1; }
legA9() { # as run_e11.sh / run_e9.sh
  local C=$1
  if ! grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null; then
    bash $T/diskguard.sh $LOG 3; echo "leg $C start $(date -Is)" >> $LOG
    bash $W/openfoam/e6/run_leg_e6.sh A $BASE $C 0.325 0.0025 $2 "" "0.305 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325" > $E/logs/$C.runleg 2>&1
    echo "leg $C rc=$? $(date -Is)" >> $LOG
  fi
  budget $C $E/legs/${C}_full "0.31 0.3125" $VA 2e-5 --pairs --leg $E/legs/$C --flow-mon "$FMA" --nox-mon "$NMA"
  echo -e "leg\t$C\t$(tail -1 $E/legs/$C/log.walltime)\t$(date -Is)" >> $PROG; }
eval "$(sed -n '/^idle_block()/,/^}/p' $W/openfoam/e11/rerun_caseB.sh)"
bench() { # cores name model_dir  (as run_e11.sh)
  [ -f $X/bench/$2_p10/summary.json ] && return 0
  bash $T/diskguard.sh $LOG 3
  taskset -c $1 bash $W/openfoam/e2f/run_bench_keep.sh $2_p10 --mode premixed --phi 1.0 --model $3 > $X/bench/$2_p10.out 2>&1; local rc=$?
  local sl=$($P -c "import json;d=json.load(open('$X/bench/$2_p10/summary.json'));print(d.get('S_L'))" 2>/dev/null)
  echo -e "bench\t$2\t$sl\trc=$rc\t$(date -Is)" >> $PROG; echo "bench $2 S_L $sl $(date -Is)" >> $LOG; }
( legA9 caseA25_e11m8 8-15 ) & sleep 2
( C=caseB_e11m8_10ms
  for try in 1 2 3; do
    grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null && ! grep -q "rc=1" $E/legs/$C/log.walltime && break
    [ -d $E/legs/$C ] && mkdir -p $FL && mv $E/legs/$C $FL/${C}_try$((try-1))_$(date +%H%M) && rm -rf $E/legs/${C}_full $E/budget/$C.log
    b=""; while [ -z "$b" ]; do b=$(idle_block); done
    echo "leg $C try $try on idle block $b $(date -Is)" >> $LOG
    legB $C "" $b
  done ) & sleep 2
( bench 4-7 M8 $BASE; onestep e11m8 "" ) & sleep 2
wait
echo "E11b driver done $(date -Is)" >> $LOG
