#!/usr/bin/env python3
"""usage: cpuguard.py SID LOG [--stop-above 12.5] [--resume-below 11.5] [--resume-hold 60]
Keeps E2 (every process of session SID) from competing with other jobs on sim1: every 5 s it measures the CPU used by
everything else (busy cores from /proc/stat minus the cores used by session SID). Above --stop-above cores it sends
SIGSTOP to the whole session; it sends SIGCONT once the others stay below --resume-below for --resume-hold s.
Exits when the session has no processes left."""
import os, sys, time, signal, argparse
ap = argparse.ArgumentParser(); ap.add_argument("sid", type=int); ap.add_argument("log")
ap.add_argument("--stop-above", type=float, default=12.5); ap.add_argument("--resume-below", type=float, default=11.5)
ap.add_argument("--resume-hold", type=float, default=60); a = ap.parse_args()
HZ = os.sysconf("SC_CLK_TCK"); me = os.getpid()
def busy():
    f = open("/proc/stat").readline().split()[1:]; v = list(map(int, f)); return sum(v) - v[3] - v[4]
def procs():
    out = {}
    for p in os.listdir("/proc"):
        if not p.isdigit() or int(p) == me: continue
        try: s = open(f"/proc/{p}/stat").read()
        except OSError: continue
        r = s[s.rindex(")") + 2:].split()
        if int(r[3]) == a.sid: out[int(p)] = int(r[11]) + int(r[12])
    return out
def log(m):
    with open(a.log, "a") as f: f.write(f"cpuguard: {m} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n")
def sig(ps, s):
    for p in ps:
        try: os.kill(p, s)
        except OSError: pass
paused, low_since = False, None
b0, p0 = busy(), procs(); log(f"start sid {a.sid}, stop above {a.stop_above} cores")
while True:
    time.sleep(5); b1, p1 = busy(), procs()
    if not p1:
        if paused: pass
        log("session gone, exit"); break
    ours = sum(p1[p] - p0.get(p, p1[p]) for p in p1) / HZ / 5; tot = (b1 - b0) / HZ / 5; others = tot - ours
    b0, p0 = b1, p1
    if not paused and others > a.stop_above:
        sig(p1, signal.SIGSTOP); paused = True; low_since = None; log(f"PAUSE others {others:.1f} cores")
    elif paused:
        sig(p1, signal.SIGSTOP)   # also stop children started just before the pause
        if others < a.resume_below:
            low_since = low_since or time.time()
            if time.time() - low_since >= a.resume_hold:
                sig(p1, signal.SIGCONT); paused = False; log(f"RESUME others {others:.1f} cores")
        else: low_since = None
