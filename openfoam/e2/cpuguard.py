#!/usr/bin/env python3
"""usage: cpuguard.py LOG SID [SID ...] [--level 4:0-15 --level 8:4-7,12-15] [--keep 12-15] [--resume-hold 60]
Makes E2 (every process of the given sessions and their descendants) yield to other jobs on sim1. Every 5 s it measures
the CPU used by everything else (busy cores from /proc/stat minus E2's own), averaged over the last 15 s, and picks the
allowed CPU set: the first --level T:CPUS with others < T, else --keep (never frozen). E2 processes whose affinity is not
inside the allowed set get SIGSTOP; the driver shells (bash/sleep, no CPU) are never stopped. A larger set is granted
only after the others stayed below 0.7 x its threshold for --resume-hold s.
History: 9 Dec single tier (others > 12.5 -> stop all); 10 Dec 12:20 tiers (> 1 core -> keep 12-15, > 12.5 -> stop all);
10 Dec 17:20 (Javier: "load 11/16, use some cores"): 12-15 never frozen; 4-7 also while others < 8; all while others < 4;
with --driver, frozen work is moved onto 12-15 whenever those cores sit idle (e.g. r5 leg/bench pinned to 0-3, then r6)."""
import os, time, signal, argparse, collections
def cpus(s):
    out = set()
    for part in s.split(","):
        lo, _, hi = part.partition("-"); out |= set(range(int(lo), int(hi or lo) + 1))
    return out
ap = argparse.ArgumentParser(); ap.add_argument("log"); ap.add_argument("sids", type=int, nargs="+")
ap.add_argument("--level", action="append", default=None); ap.add_argument("--keep", default="12-15")
ap.add_argument("--resume-hold", type=float, default=60)
ap.add_argument("--driver", type=int, default=0, help="driver pid: when --keep is idle, move the first frozen unit "
                "(subtree of a direct child of the driver, lowest pid first) onto --keep")
a = ap.parse_args()
LEVELS = sorted((float(t), cpus(c), c) for t, c in (l.split(":") for l in (a.level or ["4:0-15", "8:4-7,12-15"])))
LEVELS.append((float("inf"), cpus(a.keep), a.keep))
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
    e2 = {p for p, (pp, sid, _) in allp.items() if sid in SIDS}
    grow = True
    while grow:
        new = {p for p, (pp, sid, _) in allp.items() if p not in e2 and pp in e2}; e2 |= new; grow = bool(new)
    for p in e2: out[p] = allp[p][2]
    procs.tree = allp
    return out
def ok(p, allowed):
    try:
        if open(f"/proc/{p}/comm").read().strip() in ("bash", "sleep"): return True
        return os.sched_getaffinity(p) <= allowed
    except OSError: return True
def log(m):
    with open(a.log, "a") as f: f.write(f"cpuguard: {m} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n")
def sig(ps, s):
    for p in ps:
        try: os.kill(p, s)
        except OSError: pass
cur, low_since, hist = len(LEVELS) - 1, None, collections.deque(maxlen=3)
b0, p0 = busy(), procs(); log(f"start sids {sorted(SIDS)}, levels {[(t, c) for t, _, c in LEVELS]}")
while True:
    time.sleep(5); b1, p1 = busy(), procs()
    if not p1: log("no E2 process left, exit"); break
    ours = sum(p1[p] - p0.get(p, p1[p]) for p in p1) / HZ / 5; others = (b1 - b0) / HZ / 5 - ours
    b0, p0 = b1, p1; hist.append(others); o = sum(hist) / len(hist)
    want = next(i for i, (t, _, _) in enumerate(LEVELS) if o < t)
    if want > cur:
        cur, low_since = want, None; log(f"shrink to cpus {LEVELS[cur][2]} (others {o:.1f} cores)")
    elif want < cur:
        if o < 0.7 * LEVELS[cur - 1][0]:
            low_since = low_since or time.time()
            if time.time() - low_since >= a.resume_hold:
                cur, low_since = cur - 1, None; log(f"grow to cpus {LEVELS[cur][2]} (others {o:.1f} cores)")
        else: low_since = None
    else: low_since = None
    allowed = LEVELS[cur][1]
    KEEPSET = LEVELS[-1][1]
    if a.driver and a.driver in p1:
        tree = procs.tree
        def cpu_proc(p):
            try: return open(f"/proc/{p}/comm").read().strip() not in ("bash", "sleep")
            except OSError: return False
        def on_keep(p):
            try: return os.sched_getaffinity(p) <= KEEPSET
            except OSError: return False
        keep_busy = any(cpu_proc(p) and on_keep(p) for p in p1)
        idle_n = 0 if keep_busy else getattr(procs, "idle_n", 0) + 1; procs.idle_n = idle_n
        if idle_n >= 3:   # keep cores idle for 15 s: move the first unit with frozen work onto them
            for u in sorted(q for q, (pp, _, _) in tree.items() if pp == a.driver):
                sub = {u}; grow = True
                while grow:
                    new = {q for q, (pp, _, _) in tree.items() if q not in sub and pp in sub}; sub |= new; grow = bool(new)
                if any(cpu_proc(q) and not ok(q, allowed) for q in sub):
                    for q in sub:   # every thread of every process
                        try: tids = os.listdir(f"/proc/{q}/task")
                        except OSError: tids = []
                        for t in tids:
                            try: os.sched_setaffinity(int(t), KEEPSET)
                            except OSError: pass
                    procs.idle_n = 0; log(f"moved unit {u} ({len(sub)} procs) onto {a.keep}"); break
    sig([p for p in p1 if not ok(p, allowed)], signal.SIGSTOP)
    sig([p for p in p1 if ok(p, allowed)], signal.SIGCONT)
