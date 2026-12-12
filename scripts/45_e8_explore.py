#!/usr/bin/env python3
"""E8 exploration (docs/experiments/LOG.md section "E8"): physics pairs that cover the own-flame drift directions.

  python scripts/45_e8_explore.py OUT_DIR BENCH_DIR [BENCH_DIR ...] --ref ARC22_BENCH_DIR [--n 300000] [--np 14]

Starting states: the cells with 600-2400 K of each model's own bench flame (BENCH_DIR/0.01, premixed phi 1.0). They
are STARTING STATES ONLY (saved to starts.npz with excluded = True) and never become training pairs. Labels and
trajectories: ARC22 C kernel only (chemmanifold.general_sampling.ARC, 0D constant pressure, BDF).
Families (each from every starting state, `--repeats` times with fresh random numbers):
  X1 ARC22 0D trajectory from the state, t_end log-uniform in [1, 30] ms, n_keep states at log-spaced times
  X2 trace perturbation: 1-6 of HO2, H2O2, N2O, NO2, HCN, H2 multiplied by 10^U(-1, 1); the element balance of the
     start is re-closed on CO2/H2O/N2/O2 (ARC projection); T from the start's enthalpy; then X1
  X3 random-pair mixing: Y = f Y_start + (1 - f) Y_ref, h likewise, f ~ U(0, 1), Y_ref a random cell of the ARC22
     bench flame; T from h; then X1
Selection: per family, the trajectory states are balanced over the LOG T bands (equal count per non-empty band,
water-filling), N/6 states per family (+3 % for failures) are labelled with the ARC22 kernel at 2 dt each,
log-uniform in [1e-6, 1e-3] s (the D6 seeded-pair dt grid, scripts/28), and each family is cut to N/3 pairs.
Output OUT_DIR/pairs_e8.npz (T, Y, dt, dY, family, species, origin "physics-seeded"), starts.npz, summary.json.
"""
import argparse, json, os, re, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from multiprocessing import Pool
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs

TRACE = ("HO2", "H2O2", "N2O", "NO2", "HCN", "H2")
BANDS = np.array([300, 450, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2400.0])
_W = {}


def rd(p):
    s = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    if m:
        n = int(m.group(1))
        return np.array(s[m.end():].split(None, n)[:n], float)
    return None


def load_flame(d, species):
    T = rd(f"{d}/T")
    Y = np.stack([rd(f"{d}/{s}") if os.path.exists(f"{d}/{s}") else np.zeros(len(T)) for s in species], 1)
    return T, np.maximum(Y, 0.0)


def _init():
    if "arc" not in _W:
        _W["arc"] = gs.ARC()
        _W["gas"] = ct.Solution(gs.SKEL)
        _W["idx"] = [_W["gas"].species_index(s) for s in _W["arc"].ode]
    return _W["arc"], _W["gas"], _W["idx"]


def _h(T, Y):
    arc, gas, idx = _init()
    y = np.zeros(gas.n_species); y[idx] = Y
    gas.TPY = T, gs.P0, y
    return gas.enthalpy_mass


def _T(h, Y, T0):
    arc, gas, idx = _init()
    y = np.zeros(gas.n_species); y[idx] = Y
    gas.TPY = T0, gs.P0, y
    gas.HPY = h, gs.P0, y
    return gas.T


def _traj(job):
    """job = (family, T0, Y0, seed, ref_T, ref_Y): build the family's initial state, then an ARC22 trajectory."""
    fam, T0, Y0, seed, rT, rY, n_keep = job
    arc, gas, idx = _init()
    rng = np.random.default_rng(seed)
    try:
        T, Y = T0, Y0.copy()
        if fam == "X2":
            h0 = _h(T0, Y0)
            m = rng.choice(len(TRACE), rng.integers(1, len(TRACE) + 1), replace=False)
            for j in m:
                Y[arc.ode.index(TRACE[j])] *= 10 ** rng.uniform(-1, 1)
            Y = arc.project(Y, arc.elements(Y0))
            T = _T(h0, Y, T0)
        elif fam == "X3":
            f = rng.uniform()
            h = f * _h(T0, Y0) + (1 - f) * _h(rT, rY)
            Y = f * Y0 + (1 - f) * rY
            T = _T(h, Y, f * T0 + (1 - f) * rT)
        t_end = 10 ** rng.uniform(-3, np.log10(0.03))
        r = gs.label_arc(arc, T, Y, np.geomspace(1e-6, t_end, n_keep))
        if r[0] is None:
            return None
        Ts = np.concatenate([[T], r[2]]); Ys = np.vstack([Y[None], r[1]])
        ok = np.isfinite(Ts) & (Ts > 250) & (Ts < 3500)
        return fam, Ts[ok], Ys[ok]
    except Exception:
        return None


def _label(args):
    arc, gas, idx = _init()
    T, Y, dts = args
    try:
        r = gs.label_arc(arc, T, Y, dts)
    except Exception:
        return None
    return None if r[0] is None else r


def band_select(T, n, rng):
    """Indices of n states balanced over BANDS (water-filling over the non-empty bands)."""
    b = np.clip(np.searchsorted(BANDS, T, side="right") - 1, 0, len(BANDS) - 2)
    groups = [rng.permutation(np.where(b == k)[0]) for k in range(len(BANDS) - 1)]
    take = np.zeros(len(groups), int); left = n
    while left > 0:
        open_ = [k for k, g in enumerate(groups) if take[k] < len(g)]
        if not open_:
            break
        q = max(1, left // len(open_))
        for k in open_:
            add = min(q, len(groups[k]) - take[k], left)
            take[k] += add; left -= add
            if left == 0:
                break
    return np.concatenate([g[:t] for g, t in zip(groups, take)]), take


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("benches", nargs="+")
    ap.add_argument("--ref", required=True, help="ARC22 bench flame dir (time dir with T and species)")
    ap.add_argument("--n", type=int, default=300000)
    ap.add_argument("--repeats", type=int, default=2)
    ap.add_argument("--n-keep", type=int, default=16)
    ap.add_argument("--np", type=int, default=14)
    ap.add_argument("--seed", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    arc = gs.ARC()
    sp = arc.ode
    rng = np.random.default_rng(a.seed)
    sT, sY, src = [], [], []
    for d in a.benches:
        T, Y = load_flame(d, sp)
        k = (T >= 600) & (T <= 2400)
        sT.append(T[k]); sY.append(Y[k]); src += [os.path.basename(os.path.dirname(d.rstrip("/")))] * int(k.sum())
    sT, sY, src = np.concatenate(sT), np.concatenate(sY), np.array(src)
    np.savez(os.path.join(a.out, "starts.npz"), T=sT, Y=sY, source=src, excluded=np.ones(len(sT), bool),
             species=np.array(sp))
    rT, rY = load_flame(a.ref, sp)
    print(f"[starts] {len(sT)} cells 600-2400 K from {len(a.benches)} own flames; ARC22 ref flame {len(rT)} cells", flush=True)
    jobs = []
    for rep in range(a.repeats):
        for fam in ("X1", "X2", "X3"):
            for i in range(len(sT)):
                j = rng.integers(len(rT))
                jobs.append((fam, sT[i], sY[i], int(rng.integers(2 ** 62)), rT[j], rY[j], a.n_keep))
    with Pool(a.np) as pool:
        res = pool.map(_traj, jobs, chunksize=8)
    S = {f: ([], []) for f in ("X1", "X2", "X3")}
    nfail = 0
    for r in res:
        if r is None:
            nfail += 1; continue
        S[r[0]][0].append(r[1]); S[r[0]][1].append(r[2])
    t1 = time.time()
    print(f"[traj] {len(jobs)} trajectories ({nfail} failed) in {t1 - t0:.0f} s", flush=True)
    per_fam = a.n // 3
    n_states = int(np.ceil(per_fam / 2 * 1.03))
    lo, hi = np.log10(1e-6), np.log10(1e-3)
    out = {k: [] for k in ("T", "Y", "dt", "dY", "family")}
    summ = {"starts": int(len(sT)), "trajectories": len(jobs), "traj_failed": nfail, "families": {}}
    for fam in ("X1", "X2", "X3"):
        T = np.concatenate(S[fam][0]); Y = np.concatenate(S[fam][1])
        sel, take = band_select(T, n_states, rng)
        lab = [(T[i], Y[i], 10 ** rng.uniform(lo, hi, 2)) for i in sel]
        with Pool(a.np) as pool:
            rr = pool.map(_label, lab, chunksize=16)
        P = {k: [] for k in ("T", "Y", "dt", "dY")}
        for (Ti, Yi, _), r in zip(lab, rr):
            if r is None:
                continue
            for d, yn in zip(r[0], r[1]):
                P["T"].append(Ti); P["Y"].append(Yi); P["dt"].append(d); P["dY"].append(yn - Yi)
        P = {k: np.array(v) for k, v in P.items()}
        keep = np.sort(rng.choice(len(P["T"]), min(per_fam, len(P["T"])), replace=False))
        for k in P:
            out[k].append(P[k][keep])
        out["family"].append(np.full(len(keep), fam))
        bands = np.bincount(np.clip(np.searchsorted(BANDS, P["T"][keep], side="right") - 1, 0, 9), minlength=10)
        summ["families"][fam] = {"pool_states": int(len(T)), "selected_states": int(len(sel)), "pairs": int(len(keep)),
                                 "label_failures": int(sum(r is None for r in rr)), "pairs_per_band": bands.tolist()}
        print(f"[{fam}] pool {len(T)} states, {len(sel)} selected, {len(keep)} pairs, per band {bands.tolist()} "
              f"({time.time() - t0:.0f} s)", flush=True)
    out = {k: np.concatenate(v) for k, v in out.items()}
    np.savez(os.path.join(a.out, "pairs_e8.npz"), species=np.array(sp), origin="physics-seeded", **out)
    summ["pairs"] = int(len(out["T"])); summ["wall_s"] = time.time() - t0
    json.dump(summ, open(os.path.join(a.out, "summary.json"), "w"), indent=1)
    print(f"[e8] {summ['pairs']} pairs in {summ['wall_s']:.0f} s -> {a.out}/pairs_e8.npz")


if __name__ == "__main__":
    main()
