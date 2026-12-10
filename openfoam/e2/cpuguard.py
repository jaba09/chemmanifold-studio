#!/usr/bin/env python3
"""usage: cpuguard.py LOG SID [SID ...] [--keep-cpus 12-15] [--tier1 1.0] [--tier2 12.5] [--resume-hold 60]
Makes E2 (every process of the given sessions) yield to other jobs on sim1. Every 5 s it measures the CPU used by
everything else (busy cores from /proc/stat minus E2's own), averaged over the last 15 s:
  tier 1: others > --tier1 cores  -> SIGSTOP every E2 process whose CPU affinity is not inside --keep-cpus
          (the runs pinned to cores 12-15 keep going, i.e. E2 falls back to 4 cores);
  tier 2: others > --tier2 cores  -> SIGSTOP all E2 processes.
A tier is lifted (SIGCONT) once the others stay below 0.7 x its threshold for --resume-hold s.
(Before 2026-12-10 12:25 the guard had tier 2 only, single session, and missed the MPI ranks of the legs.) Exits when no E2 process is left."""
import os, time, signal, argparse, collections
ap = argparse.ArgumentParser(); ap.add_argument("log"); ap.add_argument("sids", type=int, nargs="+")
ap.add_argument("--keep-cpus", default="12-15"); ap.add_argument("--tier1", type=float, default=1.0)
ap.add_argument("--tier2", type=float, default=12.5); ap.add_argument("--resume-hold", type=float, default=60)
a = ap.parse_args()
lo, hi = map(int, a.keep_cpus.split("-")); KEEP = set(range(lo, hi + 1))
HZ = os.sysconf("SC_CLK_TCK"); me = os.getpid(); SIDS = set(a.sids)
def busy():
    v = list(map(int, open("/proc/stat").readline().split()[1:])); return sum(v) - v[3] - v[4]
def procs():
    out, allp = {}, {}
    for p in os.listdir("/proc"):
        if not p.isdigit() or int(p) == me: continue
        try: s = open(f"/proc/{p}/stat").read()
        except OSError: continue
        r = s[s.rindex(")") + 2:].split()
        allp[int(p)] = (int(r[1]), int(r[3]), int(r[11]) + int(r[12]))
    # E2 = processes in the E2 sessions and all their descendants (MPI ranks run in sessions of their own)
    e2 = {p for p, (pp, sid, _) in allp.items() if sid in SIDS}
    grow = True
    while grow:
        new = {p for p, (pp, sid, _) in allp.items() if p not in e2 and pp in e2}; e2 |= new; grow = bool(new)
    for p in e2: out[p] = allp[p][2]
    return out
def kept(p):   # tier 1 leaves alone: work pinned inside KEEP, and the driver shells (bash/sleep use no CPU; stopping
    try:        # them would also block the pinned slot's next steps)
        if open(f"/proc/{p}/comm").read().strip() in ("bash", "sleep"): return True
        return os.sched_getaffinity(p) <= KEEP
    except OSError: return True
def log(m):
    with open(a.log, "a") as f: f.write(f"cpuguard: {m} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n")
def sig(ps, s):
    for p in ps:
        try: os.kill(p, s)
        except OSError: pass
tier, low_since, hist = 0, None, collections.deque(maxlen=3)
b0, p0 = busy(), procs(); log(f"start sids {sorted(SIDS)}, keep {a.keep_cpus}, tier1 > {a.tier1}, tier2 > {a.tier2} cores")
while True:
    time.sleep(5); b1, p1 = busy(), procs()
    if not p1: log("no E2 process left, exit"); break
    ours = sum(p1[p] - p0.get(p, p1[p]) for p in p1) / HZ / 5; others = (b1 - b0) / HZ / 5 - ours
    b0, p0 = b1, p1; hist.append(others); o = sum(hist) / len(hist)
    want = 2 if o > a.tier2 else (1 if o > a.tier1 else 0)
    if want > tier:
        tier, low_since = want, None; log(f"TIER {tier} (others {o:.1f} cores): stop {'all' if tier == 2 else 'E2 outside ' + a.keep_cpus}")
    elif tier > 0:
        thr = a.tier2 if tier == 2 else a.tier1
        if o < 0.7 * thr:
            low_since = low_since or time.time()
            if time.time() - low_since >= a.resume_hold:
                tier = 1 if (tier == 2 and o > a.tier1) else 0; low_since = None
                log(f"RESUME to tier {tier} (others {o:.1f} cores)")
                if tier == 0: sig(p1, signal.SIGCONT)
                else: sig([p for p in p1 if kept(p)], signal.SIGCONT)
        else: low_since = None
    if tier == 2: sig(p1, signal.SIGSTOP)
    elif tier == 1: sig([p for p in p1 if not kept(p)], signal.SIGSTOP)
