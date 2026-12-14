#!/usr/bin/env python3
"""E10 exploration (docs/experiments/LOG.md section "E10"): physics pairs started from ARC22 Case A states.

  python scripts/48_e10_explore.py OUT_DIR CTRL_CASE [--times 0.3025 ... 0.325] [--n 300000] [--np 14]

Starting states: the cells of the ARC22 Case A control (FIXWALL; CTRL_CASE = reconstructed ASCII case with all 22
species, restored from the Dropbox archive of caseA_arc22_ctrl_fix) at the saved times, 450-2400 K. They are
STARTING STATES ONLY (starts.npz, excluded = True) and never become training pairs. Labels and trajectories: ARC22 C
kernel only (chemmanifold.general_sampling.ARC, 0D constant pressure, BDF), through scripts/45_e8_explore.py.

Grid: T bands 450-600-800-1000-1200-1400-1600-1800-2000-2400 K x Bilger mixture-fraction bands
ZB (fuel = CH4, air = O2 0.233 / N2 0.767, both 300 K as in the Case A inlets; Z_st = 0.055).
Failure regions (x2 weight, LOG "E10"): rich core = Y_CH4 0.1-0.25 and 1050-1400 K; lean nozzle preheat = Z < Z_st
and 450-1000 K (operational definition, the LOG does not give one in state space).
Starts: drawn with probability proportional to w / n_bin(cell) (uniform over non-empty grid bins) with w = 2 in a
failure region and 1 elsewhere.
Families (same machinery as E8; X2 of E8 is not used):
  X1 ARC22 0D trajectory from the start, t_end log-uniform in [1, 30] ms, n_keep states at log-spaced times
  X3 random-pair mixing of two Case A starting states: Y = f Y_a + (1 - f) Y_b, h likewise, f ~ U(0, 1), then X1
  X4 mixing of a Case A starting state with the pure fuel or the pure air stream (each with p 0.5; the Z 0-1 line),
     f ~ U(0, 1), then X1
Selection: per family, trajectory states are balanced over the (T band x Z band) grid by weighted water-filling (bin
quota proportional to 1 + the fraction of the bin's pool states in a failure region, i.e. x2 for a bin entirely in
one); N_fam / 2 states (+3 %) are labelled with the ARC22 kernel at 2 dt each, log-uniform in [1e-6, 1e-3] s, and each
family is cut to its N_fam pairs (X1 N/2, X3 N/4, X4 N/4). Any imbalance is reported in summary.json.
Output OUT_DIR/pairs_e10.npz (T, Y, dt, dY, family, species, origin "physics-seeded"), starts.npz, summary.json.
"""
import argparse, importlib.util, json, os, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
_spec = importlib.util.spec_from_file_location("e8x", os.path.join(HERE, "45_e8_explore.py"))
e8 = importlib.util.module_from_spec(_spec); sys.modules["e8x"] = e8; _spec.loader.exec_module(e8)
from chemmanifold import general_sampling as gs

TB = np.array([450, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2400.0])
ZB = np.array([0, 0.02, 0.04, 0.055, 0.07, 0.10, 0.15, 0.25, 0.5, 1.0 + 1e-9])
ZST = 0.055
W = {"C": 12.011, "H": 1.008, "O": 15.999}
TIMES = "0.3025 0.305 0.3075 0.31 0.3125 0.315 0.3175 0.32 0.3225 0.325".split()


def bilger_coef(species):
    import cantera as ct
    g = ct.Solution(gs.SKEL)
    c = []
    for s in species:
        k = g.species_index(s)
        nC, nH, nO = (g.n_atoms(k, e) for e in ("C", "H", "O"))
        c.append((2 * nC + 0.5 * nH - nO) / g.molecular_weights[k])
    c = np.array(c)
    yf = np.zeros(len(species)); yf[species.index("CH4")] = 1
    yo = np.zeros(len(species)); yo[species.index("O2")] = 0.233; yo[species.index("N2")] = 0.767
    bf, bo = c @ yf, c @ yo
    return lambda Y: np.clip((Y @ c - bo) / (bf - bo), 0, 1), yf, yo


def bins(T, Z):
    bt = np.clip(np.searchsorted(TB, T, side="right") - 1, 0, len(TB) - 2)
    bz = np.clip(np.searchsorted(ZB, Z, side="right") - 1, 0, len(ZB) - 2)
    return bt * (len(ZB) - 1) + bz


def fail_region(T, Y, Z, ich4):
    rich = (Y[:, ich4] >= 0.1) & (Y[:, ich4] <= 0.25) & (T >= 1050) & (T <= 1400)
    lean = (Z < ZST) & (T >= 450) & (T < 1000)
    return rich | lean


def grid_select(b, f, n, rng):
    """Weighted water-filling over grid bins: bin quota proportional to 1 + mean(f in bin)."""
    nb = (len(TB) - 1) * (len(ZB) - 1)
    groups = [rng.permutation(np.where(b == k)[0]) for k in range(nb)]
    wt = np.array([1 + (f[g].mean() if len(g) else 0) for g in groups])
    take = np.zeros(nb, int); left = n
    while left > 0:
        open_ = [k for k, g in enumerate(groups) if take[k] < len(g)]
        if not open_:
            break
        ws = wt[open_] / wt[open_].sum()
        progressed = False
        for k, w in zip(open_, ws):
            q = max(1, int(left * w))
            add = min(q, len(groups[k]) - take[k], left)
            take[k] += add; left -= add; progressed |= add > 0
            if left == 0:
                break
        if not progressed:
            break
    return np.concatenate([g[:t] for g, t in zip(groups, take)]), take


def _traj4(job):
    """X4/X3 reuse the E8 X3 mixing (partner state = job[4:6]); relabel the family."""
    fam = job[0]
    r = e8._traj(("X3" if fam in ("X3", "X4") else "X1",) + tuple(job[1:]))
    return None if r is None else (fam, r[1], r[2])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("ctrl")
    ap.add_argument("--times", nargs="+", default=TIMES)
    ap.add_argument("--n", type=int, default=300000)
    ap.add_argument("--ntraj", type=int, nargs=3, default=[30000, 15000, 15000], help="trajectories X1 X3 X4")
    ap.add_argument("--n-keep", type=int, default=16)
    ap.add_argument("--np", type=int, default=14)
    ap.add_argument("--seed", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    arc = gs.ARC(); sp = list(arc.ode)
    zf, yfuel, yair = bilger_coef(sp)
    ich4 = sp.index("CH4")
    rng = np.random.default_rng(a.seed)
    sT, sY, st = [], [], []
    for t in a.times:
        T, Y = e8.load_flame(f"{a.ctrl}/{t}", sp)
        k = (T >= 450) & (T <= 2400)
        sT.append(T[k]); sY.append(Y[k]); st += [float(t)] * int(k.sum())
    sT, sY, st = np.concatenate(sT), np.concatenate(sY), np.array(st)
    sZ = zf(sY); sb = bins(sT, sZ); sf = fail_region(sT, sY, sZ, ich4)
    nbin = np.bincount(sb, minlength=(len(TB) - 1) * (len(ZB) - 1))
    p = (1 + sf) / nbin[sb]; p /= p.sum()
    np.savez(os.path.join(a.out, "starts.npz"), T=sT, Y=sY, Z=sZ, time=st, fail=sf, excluded=np.ones(len(sT), bool),
             species=np.array(sp))
    print(f"[starts] {len(sT)} cells 450-2400 K at {len(a.times)} times; failure-region cells {sf.sum()}; "
          f"non-empty bins {int((nbin > 0).sum())}", flush=True)
    jobs = []
    Tair = Tfuel = 300.0
    for fam, nt in zip(("X1", "X3", "X4"), a.ntraj):
        idx = rng.choice(len(sT), nt, p=p)
        for i in idx:
            if fam == "X3":
                j = rng.choice(len(sT), p=p); pT, pY = sT[j], sY[j]
            elif fam == "X4":
                pT, pY = (Tfuel, yfuel) if rng.uniform() < 0.5 else (Tair, yair)
            else:
                pT, pY = sT[i], sY[i]
            jobs.append((fam, sT[i], sY[i].copy(), int(rng.integers(2 ** 62)), pT, np.array(pY), a.n_keep))
    with Pool(a.np) as pool:
        res = pool.map(_traj4, jobs, chunksize=8)
    S = {f: ([], []) for f in ("X1", "X3", "X4")}
    nfail = {f: 0 for f in S}
    for jb, r in zip(jobs, res):
        if r is None:
            nfail[jb[0]] += 1; continue
        S[r[0]][0].append(r[1]); S[r[0]][1].append(r[2])
    print(f"[traj] {len(jobs)} trajectories (failed {nfail}) in {time.time() - t0:.0f} s", flush=True)
    nfam = {"X1": a.n // 2, "X3": a.n // 4, "X4": a.n - a.n // 2 - a.n // 4}
    lo, hi = np.log10(1e-6), np.log10(1e-3)
    out = {k: [] for k in ("T", "Y", "dt", "dY", "family")}
    summ = {"starts": int(len(sT)), "start_fail_region_cells": int(sf.sum()), "times": a.times,
            "T_bands": TB.tolist(), "Z_bands": ZB.tolist(), "start_cells_per_bin": nbin.reshape(len(TB) - 1, -1).tolist(),
            "trajectories": {f: n for f, n in zip(("X1", "X3", "X4"), a.ntraj)}, "traj_failed": nfail, "families": {}}
    for fam in ("X1", "X3", "X4"):
        T = np.concatenate(S[fam][0]); Y = np.concatenate(S[fam][1])
        keepT = (T >= 450) & (T <= 2400)
        T, Y = T[keepT], Y[keepT]
        Z = zf(Y); b = bins(T, Z); f = fail_region(T, Y, Z, ich4)
        n_states = int(np.ceil(nfam[fam] / 2 * 1.03))
        sel, take = grid_select(b, f, n_states, rng)
        lab = [(T[i], Y[i], 10 ** rng.uniform(lo, hi, 2)) for i in sel]
        with Pool(a.np) as pool:
            rr = pool.map(e8._label, lab, chunksize=16)
        P = {k: [] for k in ("T", "Y", "dt", "dY")}
        for (Ti, Yi, _), r in zip(lab, rr):
            if r is None:
                continue
            for d, yn in zip(r[0], r[1]):
                P["T"].append(Ti); P["Y"].append(Yi); P["dt"].append(d); P["dY"].append(yn - Yi)
        P = {k: np.array(v) for k, v in P.items()}
        keep = np.sort(rng.choice(len(P["T"]), min(nfam[fam], len(P["T"])), replace=False))
        for k in P:
            out[k].append(P[k][keep])
        out["family"].append(np.full(len(keep), fam))
        pz = zf(P["Y"][keep]); pb = bins(P["T"][keep], pz)
        grid = np.bincount(pb, minlength=len(nbin)).reshape(len(TB) - 1, -1)
        pfail = fail_region(P["T"][keep], P["Y"][keep], pz, ich4)
        poolgrid = np.bincount(b, minlength=len(nbin)).reshape(len(TB) - 1, -1)
        ne = grid[grid > 0]
        summ["families"][fam] = {"pool_states": int(len(T)), "selected_states": int(len(sel)), "pairs": int(len(keep)),
                                 "label_failures": int(sum(r is None for r in rr)),
                                 "pairs_fail_region": int(pfail.sum()), "pairs_per_grid": grid.tolist(),
                                 "pool_per_grid": poolgrid.tolist(), "nonempty_bins": int((grid > 0).sum()),
                                 "bin_min_max_median": [int(ne.min()), int(ne.max()), float(np.median(ne))],
                                 "pairs_per_T_band": grid.sum(1).tolist(), "pairs_per_Z_band": grid.sum(0).tolist()}
        print(f"[{fam}] pool {len(T)} states, {len(sel)} selected, {len(keep)} pairs, fail-region {pfail.sum()}, "
              f"bins {int((grid > 0).sum())} (min/max/med {summ['families'][fam]['bin_min_max_median']}), per T band "
              f"{grid.sum(1).tolist()}, per Z band {grid.sum(0).tolist()} ({time.time() - t0:.0f} s)", flush=True)
    out = {k: np.concatenate(v) for k, v in out.items()}
    np.savez(os.path.join(a.out, "pairs_e10.npz"), species=np.array(sp), origin="physics-seeded", **out)
    summ["pairs"] = int(len(out["T"])); summ["wall_s"] = time.time() - t0
    json.dump(summ, open(os.path.join(a.out, "summary.json"), "w"), indent=1)
    print(f"[e10] {summ['pairs']} pairs in {summ['wall_s']:.0f} s -> {a.out}/pairs_e10.npz")


if __name__ == "__main__":
    main()
