#!/bin/bash
# E11 fix (16 Dec): both Case B legs of run_e11.sh failed at start: decomposePar segfaulted (signal 11) while the
# cpuguard held it SIGSTOPped behind ANNBENCH S8 (run_e9/E9 never stopped a leg during decomposePar), so no
# processor*/0.05 existed and the solver aborted. Failed dirs moved to /home/ubuntu/runs/e11/failed_legs_20261216.
# This reruns them unchanged (legB of run_e6.sh via run_e11.sh's settings), one after the other (M4a first), each
# only once a 4-core block has been idle for 2 min, so decomposePar is not stopped; a leg whose decomposePar crashes
# again is moved aside and retried (max 3 tries). Run under its own openfoam/e11/cpuguard.py --keep none.
eval "$(sed -n '/^E=/,/^# ---- phase 1/p' /home/ubuntu/e6-wt/openfoam/e6/run_e6.sh | grep -v "driver start")"
set +eu
X=/home/ubuntu/runs/e11; LOG=$X/logs/e11.walltime; PROG=$X/progress.tsv; FL=$X/failed_legs_20261216
export E6LIB=$X/lib CHEMLIB=$X/lib
F=/home/ubuntu/runs/annbench/s3/models; CM=/home/ubuntu/runs/e2f/models
declare -A MEM=([e11a]="$CM/c0,$CM/c1,$F/resfilm_s1000,$F/resfilm_s1001" [e11b]="$CM/c2,$CM/c3,$F/resfilm_s1002,$F/resfilm_s1003")
declare -A ENS=([e11a]=$X/ens/M4a [e11b]=$X/ens/M4b)
idle_block() { # prints a 4-core block idle (< 0.3 core used per core, mpstat-free: /proc/stat) for 2 min, else nothing
  python3 - <<'P'
import time
def snap():
    d = {}
    for l in open("/proc/stat"):
        if l.startswith("cpu") and l[3].isdigit():
            f = l.split(); v = list(map(int, f[1:])); d[int(f[0][3:])] = (sum(v) - v[3] - v[4], sum(v))
    return d
a = snap(); time.sleep(120); b = snap()
u = {c: (b[c][0] - a[c][0]) / max(1, b[c][1] - a[c][1]) for c in a}
for s in (0, 4, 8, 12):
    if all(u[c] < 0.3 for c in range(s, s + 4)):
        print(f"{s}-{s+3}"); break
P
}
for k in e11a e11b; do
  C=caseB_${k}_10ms
  for try in 1 2 3; do
    grep -q "^cleaned" $E/legs/$C/log.walltime 2>/dev/null && ! grep -q "rc=1" $E/legs/$C/log.walltime && break
    [ -d $E/legs/$C ] && mv $E/legs/$C $FL/${C}_try$((try-1))_$(date +%H%M) && rm -rf $E/legs/${C}_full $E/budget/$C.log
    b=""; while [ -z "$b" ]; do b=$(idle_block); done
    echo "rerun $C try $try on idle block $b $(date -Is)" >> $LOG
    ( BASE=${ENS[$k]}; BM=${MEM[$k]}; legB $C "" $b )
  done
done
echo "rerun_caseB done $(date -Is)" >> $LOG
