#!/bin/bash
# usage: queue.sh JOBFILE   (each line: NAME make_case_1d.py-args...)
# Runs the jobs with run_bench.sh, at most 4 bench solvers at once (counting any under BENCH_ROOT), at most 2 while
# the 1-min load is above 12. Do not edit run_bench.sh while jobs run (bash reads scripts incrementally).
# Pauses (no new starts) while free disk space is below 50 MB.
HERE=$(cd "$(dirname "$0")" && pwd); B=${BENCH_ROOT:-/home/ubuntu/runs/bench1d}; mkdir -p $B
while read -r name args; do
  [ -z "$name" ] && continue; case $name in \#*) continue;; esac
  while :; do
    n=0; for p in $(pgrep -x rhoReactingBuoy); do case "$(readlink /proc/$p/cwd)" in "$B"/*) n=$((n+1));; esac; done   # all bench solvers
    n2=$(jobs -rp | wc -l); [ "$n2" -gt "$n" ] && n=$n2; load=$(cut -d' ' -f1 /proc/loadavg); free=$(df -Pm / | awk 'NR==2{print $4}')
    max=4; awk "BEGIN{exit !($load > 12)}" && max=2
    if [ "$free" -lt 50 ]; then echo "$(date -Is) PAUSE: free ${free} MB" >> $B/queue.log; touch $B/DISK_PAUSE; sleep 60; continue; fi
    [ "$n" -lt "$max" ] && break
    sleep 20
  done
  echo "$(date -Is) start $name (load $load, running $n)" >> $B/queue.log
  "$HERE/run_bench.sh" "$name" $args > "$B/$name.out" 2>&1 &
  sleep 2
done < "$1"
wait
echo "$(date -Is) queue $1 done" >> $B/queue.log
