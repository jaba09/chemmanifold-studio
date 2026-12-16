#!/usr/bin/env python3
"""E11 copy of openfoam/e6/cpuguard.py with `--keep none` (16 Dec: E11 uses idle cores only, so no shared block is kept:
with no clean block every E11 unit waits stopped). Otherwise unchanged. E6 copy of openfoam/e2/cpuguard.py v4 (+ v4w, 11 Dec: a unit with more than 4 solver ranks, a Case A leg on
8 MPI ranks, needs two adjacent clean blocks 0-7 or 8-15, never the shared KEEP block).
usage: cpuguard.py LOG DRIVER_PID SID [SID ...] [--keep 12-15] [--hold 60]
Makes E2 yield to other jobs on sim1 (v4, 10 Dec 18:05). E2 = the given sessions and all descendants; a "unit" = the
subtree of one direct child of the E2 driver (a model slot: training -> leg -> bench; later one subset bench).
Every 5 s:
  * reserved cores = union of the affinities of busy (> 0.3 core) non-E2 processes pinned to < all cores, plus enough
    extra cores (highest free first) to cover the busy non-E2 processes that are not pinned;
  * free 4-core blocks = blocks 0-3, 4-7, 8-11, 12-15 with no reserved core, free for --hold s (shrink at once);
    the --keep block is used, even if shared, only when no block is clean (Javier 17:15: E2 always keeps
    4 cores), so E2 never shares cores with a pinned job while clean cores exist;
  * every E2 unit with CPU work must sit inside one free block, one unit per block: a unit already inside a free block
    stays, others get moved (all threads re-pinned) into an unused free block, or SIGSTOP if none is left.
History: 9 Dec stop-all above 12.5 cores; 10 Dec 12:20 two tiers; 17:20 fixed core sets by load; 18:05 v4 (the
other jobs pin themselves, e.g. Case B legs on 8-15 while 0-7 idle, so blocks follow their affinity)."""
import os, time, signal, argparse
ap = argparse.ArgumentParser(); ap.add_argument("log"); ap.add_argument("driver", type=int)
ap.add_argument("sids", type=int, nargs="+"); ap.add_argument("--keep", default="12-15")
ap.add_argument("--hold", type=float, default=60)
ap.add_argument("--extra-driver", type=int, nargs="*", default=[], help="more driver pids (their sids go in SIDS)"); a = ap.parse_args()
DRIVERS = {a.driver, *a.extra_driver}
HZ = os.sysconf("SC_CLK_TCK"); me = os.getpid(); SIDS = set(a.sids); NC = os.cpu_count(); ALL = set(range(NC))
BLOCKS = [frozenset(range(i, i + 4)) for i in range(0, NC, 4)]
if a.keep == "none": KEEP = None
else: lo, hi = map(int, a.keep.split("-")); KEEP = frozenset(range(lo, hi + 1))
def log(m):
    with open(a.log, "a") as f: f.write(f"cpuguard: {m} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n")
def snap():
    t = {}
    for p in os.listdir("/proc"):
        if not p.isdigit() or int(p) == me: continue
        try: s = open(f"/proc/{p}/stat").read()
        except OSError: continue
        r = s[s.rindex(")") + 2:].split(); t[int(p)] = (int(r[1]), int(r[3]), int(r[11]) + int(r[12]), s[s.index("(") + 1:s.rindex(")")])
    return t
def subtree(t, roots):
    sub = set(roots); grow = True
    while grow:
        new = {q for q, v in t.items() if q not in sub and v[0] in sub}; sub |= new; grow = bool(new)
    return sub
def aff(p):
    try: return frozenset(os.sched_getaffinity(p))
    except OSError: return frozenset(ALL)
def tids(p):
    try: return [int(x) for x in os.listdir(f"/proc/{p}/task")]
    except OSError: return []
def pin(ps, cpus):
    for p in ps:
        for t in tids(p):
            try: os.sched_setaffinity(t, cpus)
            except OSError: pass
def sig(ps, s):
    for p in ps:
        try: os.kill(p, s)
        except OSError: pass
t0 = snap(); free_since = {b: time.time() for b in BLOCKS}; last_msg = None
log(f"v4 start driver {a.driver} sids {sorted(SIDS)} keep {a.keep}")
while True:
    time.sleep(5); t1 = snap(); dt = 5.0
    e2 = subtree(t1, [p for p, v in t1.items() if v[1] in SIDS])
    if not e2: log("no E2 process left, exit"); break
    use = {p: (t1[p][2] - t0[p][2]) / HZ / dt for p in t1 if p in t0}; t0 = t1
    reserved, unpinned = set(), 0.0
    for p, u in use.items():
        if p in e2 or u < 0.3: continue
        A = aff(p)
        if len(A) < NC: reserved |= A
        else: unpinned += u
    spare = sorted(ALL - reserved, reverse=True); k = int(round(unpinned))
    reserved |= set(spare[:k])
    now = time.time(); free = []
    for b in BLOCKS:
        if b & reserved and b != KEEP: free_since[b] = None; continue
        if free_since[b] is None: free_since[b] = now
        if b == KEEP or now - free_since[b] >= a.hold: free.append(b)
    units = sorted(q for q, v in t1.items() if v[0] in DRIVERS)
    def is_cpu(p): return t1[p][3] not in ("bash", "sleep")
    used, plan = set(), {}
    work = {u: [q for q in subtree(t1, [u]) if is_cpu(q)] for u in units}
    work = {u: w for u, w in work.items() if w}
    clean = [b for b in free if not (b & reserved)]   # shared KEEP block only when no clean block exists
    def wide(u): return sum(1 for q in work[u] if t1[q][3].startswith("rhoReacting")) > 4
    for u, w in work.items():   # oldest unit (lowest pid = earliest model) first
        A = frozenset().union(*[aff(q) for q in w])
        if wide(u):   # v4w: 8 ranks -> two adjacent clean blocks
            pairs = [(BLOCKS[i], BLOCKS[i + 1]) for i in range(0, len(BLOCKS) - 1, 2)]
            ok = [b1 | b2 for b1, b2 in pairs if b1 in clean and b2 in clean and b1 not in used and b2 not in used]
            b = next((b for b in ok if A <= b), None) or (ok[0] if ok else None)
            if b is None: plan[u] = ("stop", None); continue
            used.update(x for x in BLOCKS if x <= b); plan[u] = ("stay" if A <= b else "move", b); continue
        cur = next((b for b in clean if A <= b and b not in used), None)
        b = cur or next((b for b in clean if b not in used), None) or (KEEP if (KEEP is not None and KEEP not in used and not clean) else None)
        if b is None: plan[u] = ("stop", None); continue
        used.add(b); plan[u] = ("stay" if A <= b else "move", b)
    for u, (act, b) in plan.items():
        sub = subtree(t1, [u])
        if act == "move": pin(sub, b)
        if act == "stop": sig(work[u], signal.SIGSTOP)
        else: sig(work[u], signal.SIGCONT)
    msg = " ".join(f"{u}:{act}{'' if b is None else min(b)}" for u, (act, b) in sorted(plan.items()) if act != "stay")
    state = (tuple(sorted(min(b) for b in free)), tuple(sorted((u, act) for u, (act, _) in plan.items())))
    if state != last_msg:
        log(f"free blocks {[f'{min(b)}-{max(b)}' for b in free]}, reserved {len(reserved)} cores; units {msg or 'all in place'}"); last_msg = state
