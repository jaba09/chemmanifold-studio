#!/bin/bash
# usage: run_bench.sh NAME make_case_1d.py-args...   (serial 1D bench case under /home/ubuntu/runs/bench1d/NAME)
# Builds the case, runs it (nice 19), analyses it (bench1d_summary.jsonl line), then deletes the time directories
# and gzips the solver log and the function-object histories (disk). E2f copy: KEEPS the final field time dir (0.01) for the own-flame distance.
NAME=$1; shift
HERE=$(cd "$(dirname "$0")/../bench1d" && pwd); B=${BENCH_ROOT:-/home/ubuntu/runs/bench1d}; C=$B/$NAME
PY=/home/ubuntu/pc_moe_nox/.venv/bin/python
rm -rf "$C"
$PY "$HERE/make_case_1d.py" "$C" "$@" > /dev/null || exit 2
set +u; . /opt/ofb/ofenv.sh >/dev/null 2>&1
export LD_LIBRARY_PATH=${CHEMLIB:-/home/ubuntu/runs/covloop/lib}:$LD_LIBRARY_PATH   # CHEMLIB=/home/ubuntu/runs/bench1d/lib: E1 build (projection option)
cd "$C"
s=$(date +%s); echo "start $(date -Is) args: $*" > log.walltime
nice -n 19 ./Allrun; rc=$?
e=$(date +%s); echo "end $(date -Is) rc=$rc wall_s=$((e-s))" >> log.walltime
$PY "$HERE/bench1d_analyse.py" . > summary.json 2> log.analyse
$PY - "$C" $((e-s)) $rc <<'EOP' >> $B/bench1d_summary.jsonl
import json, sys
c, w, rc = sys.argv[1:]
try:
    d = json.load(open(c + "/summary.json"))
except Exception as ex:
    d = {"case": c.rsplit("/", 1)[-1], "error": str(ex)}
d.update(wall_s=int(w), rc=int(rc)); print(json.dumps(d))
EOP
for d in [0-9]*; do case $d in 0.orig|0.01) ;; *) [ -d "$d" ] && rm -rf "$d";; esac; done
rm -rf dynamicCode
gzip -f log.solver; tar czf postProcessing.tgz postProcessing && rm -rf postProcessing
exit $rc
