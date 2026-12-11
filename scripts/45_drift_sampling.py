#!/usr/bin/env python3
"""E2g: physics pairs along the measured own-flame drift directions (docs/experiments/LOG.md section "E2g").

  python scripts/45_drift_sampling.py OUT.npz --own FLAMEDIR [...] --arc-ref FLAMEDIR [--n-states 125000] [--np 12]
Starting states are ARC22 reference flame states only: the ARC22 OpenFOAM bench flame at phi 1.0 (--arc-ref; its
last field dir) plus Cantera free flames at phi 0.7 and 1.3 (skel43, mixture-averaged, Tu 298 K, 1 atm, projected to
the 22 ARC species). No CFD/DI data and no model output enters the labels: model own flames (--own, bench fields of
trained models) are used ONLY to measure drift directions, as per-species offsets
    off_k = log10(Y_k,own + 1e-12) - log10(Y_k,ARC22(T) + 1e-12)       (ARC22 phi 1.0 profile interpolated in T)
for every own-flame cell with T >= 450 K (all species except N2). Each new state = reference state (T, Y) with
    log10 Y_k' = log10(Y_k + 1e-12) + a * off_k,   a ~ U(0, 1.5),
off drawn (bootstrap) from own-flame cells within +-100 K of the reference T; then N2 = 1 - sum(other species)
(states with N2 < 0.5 are redrawn), same T and p. Labels: ARC22 kernel (general_sampling.label_arc) at 2 dt drawn
log-uniform in [dt_min, dt_max], as scripts/28. family = "D1" (phi 1.0 OpenFOAM ref), "D07", "D13" (Cantera flames).
"""
import argparse, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "e0"))
os.environ.setdefault("E0_LIB", "libe0_v3.so")
from multiprocessing import Pool
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs

_ARC = None


def _label(args):
    global _ARC
    if _ARC is None:
        _ARC = gs.ARC()
    T, Y, dts = args
    try:
        r = gs.label_arc(_ARC, T, Y, dts)
    except Exception:
        return None
    return None if r[0] is None else r


def read_field(d, sp):
    import foam
    T = foam.read_scalar(f"{d}/T")
    Y = np.maximum(np.stack([foam.read_scalar(f"{d}/{s}", len(T)) for s in sp], 1), 0.0)
    return T, Y


def cantera_flame(phi, arc, proj, gas):
    gas.TP = 298.0, gs.P0
    gas.set_equivalence_ratio(phi, "CH4", gs.AIR)
    fl = ct.FreeFlame(gas, width=0.03); fl.transport_model = "mixture-averaged"
    fl.set_refine_criteria(ratio=3, slope=0.06, curve=0.12)
    fl.solve(loglevel=0, auto=True)
    return fl.T, proj(fl.Y.T)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--own", nargs="+", required=True, help="own-flame field dirs (drift directions only)")
    ap.add_argument("--arc-ref", required=True, help="ARC22 phi 1.0 bench field dir")
    ap.add_argument("--n-states", type=int, default=125000)
    ap.add_argument("--amp", type=float, default=1.5)
    ap.add_argument("--dt-min", type=float, default=1e-6)
    ap.add_argument("--dt-max", type=float, default=1e-3)
    ap.add_argument("--np", type=int, default=12)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    gas = ct.Solution(gs.SKEL); arc = gs.ARC(); proj = gs.Projector(gas, arc)
    sp = arc.ode; iN2 = sp.index("N2"); oth = [k for k in range(22) if k != iN2]
    lg = lambda Y: np.log10(np.maximum(Y, 0.0) + 1e-12)
    # ARC22 phi 1.0 reference profile (sorted in T) and the offsets of every own-flame cell
    Ta, Ya = read_field(a.arc_ref, sp)
    o = np.argsort(Ta); Ta_s, La_s = Ta[o], lg(Ya[o])
    offT, off = [], []
    for d in a.own:
        T, Y = read_field(d, sp); m = T >= 450.0
        La = np.stack([np.interp(T[m], Ta_s, La_s[:, k]) for k in range(22)], 1)
        offT.append(T[m]); off.append(lg(Y[m]) - La)
    offT, off = np.concatenate(offT), np.concatenate(off); off[:, iN2] = 0.0
    print(f"[offsets] {len(offT)} own-flame cells from {len(a.own)} flames; median |off| per species: " +
          " ".join(f"{s}:{v:.2f}" for s, v in sorted(zip(sp, np.median(np.abs(off), 0)), key=lambda t: -t[1])[:8]))
    # reference states: ARC22 OpenFOAM phi 1.0 + Cantera phi 0.7 / 1.3, T >= 450 K
    refs = {"D1": (Ta, Ya)}
    for phi, tag in ((0.7, "D07"), (1.3, "D13")):
        refs[tag] = cantera_flame(phi, arc, proj, gas)
        print(f"[ref] {tag}: {len(refs[tag][0])} flame points, Tmax {refs[tag][0].max():.0f} K")
    tags = list(refs)
    sT, sY, fam = [], [], []
    order = np.argsort(offT); offT_s = offT[order]
    while len(sT) < a.n_states:
        tag = tags[rng.integers(len(tags))]; T0, Y0 = refs[tag]
        hot = np.where(T0 >= 450.0)[0]; i = hot[rng.integers(len(hot))]
        lo, hi = np.searchsorted(offT_s, [T0[i] - 100.0, T0[i] + 100.0])
        if hi <= lo:
            continue
        j = order[rng.integers(lo, hi)]
        L = lg(Y0[i]) + rng.uniform(0, a.amp) * off[j]
        Y = 10.0 ** L; Y[Y < 2e-12] = 0.0
        Y[iN2] = 0.0; Y[iN2] = 1.0 - Y[oth].sum()
        if Y[iN2] < 0.5:
            continue
        sT.append(T0[i]); sY.append(Y); fam.append(tag)
    sT, sY = np.array(sT), np.array(sY)
    lo, hi = np.log10(a.dt_min), np.log10(a.dt_max)
    jobs = [(sT[i], sY[i], 10 ** rng.uniform(lo, hi, 2)) for i in range(len(sT))]
    with Pool(a.np) as pool:
        res = pool.map(_label, jobs, chunksize=64)
    P = {"T": [], "Y": [], "dt": [], "dY": [], "family": []}
    nf = 0
    for i, r in enumerate(res):
        if r is None:
            nf += 1; continue
        for d, yn in zip(r[0], r[1]):
            P["T"].append(sT[i]); P["Y"].append(sY[i]); P["dt"].append(d); P["dY"].append(yn - sY[i]); P["family"].append(fam[i])
    P = {k: np.array(v) for k, v in P.items()}
    np.savez(a.out, species=np.array(sp), origin="physics-seeded", **P)
    print(f"[drift] {len(P['T'])} pairs from {len(sT)} states ({nf} label failures): " +
          ", ".join(f"{t} {int((P['family'] == t).sum())}" for t in tags))


if __name__ == "__main__":
    main()
