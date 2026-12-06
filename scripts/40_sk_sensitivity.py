#!/usr/bin/env python3
"""E0/H1: band-wise flame-speed sensitivities s_k = d ln S_L / d ln omega_k for ARC22.

Plan "A hypothesis-driven plan to replace COVLOOP", section "The research question".
Uses the ARC22 1D premixed solver of mechanisms/arc_gri30_nox22/validation/flame1d.py (constant-Lewis
transport as in the OpenFOAM burners). The chemical source (all species and the chemical dT/dt) is
multiplied by (1 + eps * w_k(T)), where w_k is a smooth window (10 K tanh edges) on temperature band k.
s_k is the central difference (ln S_L(+eps) - ln S_L(-eps)) / (2 eps). An all-band run checks sum(s_k).

Usage: ARC_LIB=/tmp/libarc.so python3 scripts/40_sk_sensitivity.py [--phi 0.7 1.0 1.3] [--eps 0.1] [--workers 4]
Writes results/e0/sk_sensitivity.csv (phi, band_lo, band_hi, s_k, SL_plus, SL_minus, SL_base) and the base S_L.
"""
import argparse, os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL = os.path.join(ROOT, "mechanisms", "arc_gri30_nox22", "validation")
sys.path.insert(0, VAL)
EDGES = [300, 450, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2400]
WIDTH = 10.0
CACHE = os.environ.get("SK_CACHE", "/tmp/sk_cache")
TEND_PERT = 3e-3
NGRID = int(os.environ.get("SK_N", "600"))  # flame1d default 1200; s_k is a ratio at fixed resolution


def window(T, lo, hi):
    return 0.5 * (np.tanh((T - lo) / WIDTH) - np.tanh((T - hi) / WIDTH))


def flame_speed(args):
    phi, lo, hi, eps = args
    import flame1d as F
    _, fg = F.cantera_SL("gri30.yaml", phi)
    lam = F.lam_fit(fg)
    m = F.Model("arc", phi, lam, N=NGRID)
    base_rhs = F.Model.rhs.__get__(m)
    N, nv, ns = m.N, m.nv, m.ns
    import ctypes
    if eps != 0.0:
        def rhs(t, y, m=m):
            y = np.ascontiguousarray(y)
            chem = np.empty_like(y)
            m.fn(F.P, N, y.ctypes.data_as(F.D), chem.ctypes.data_as(F.D))
            tot = base_rhs(t, y)  # chemistry + transport
            T = y.reshape(N, nv)[:, ns]
            f = (eps * window(T, lo, hi))[:, None]
            return tot + (chem.reshape(N, nv) * f).ravel()
        m.rhs = rhs
    t0 = time.time()
    base = os.path.join(CACHE, "base_phi%.2f.npy" % phi)
    if eps == 0.0 and os.path.exists(base + ".txt"):
        return tuple(np.loadtxt(base + ".txt"))
    if eps == 0.0:
        t, fr, v, wall, sol = m.run()
        np.save(base, sol.y[:, -1])
        late = v[len(v) // 2:]
        np.savetxt(base + ".txt", [[phi, lo, hi, eps, late.mean(), late.std(), time.time() - t0]])
    else:  # restart (each result cached in CACHE/res_*.txt, so an interrupted run resumes)
        rf = os.path.join(CACHE, "res_phi%.2f_%g_%g_%+g.txt" % (phi, lo, hi, eps))
        if os.path.exists(rf):
            return tuple(np.loadtxt(rf))
        # restart from the converged ARC22 flame; the speed relaxes within about one flame time
        m.y0 = np.load(base)
        t, fr, v, wall, sol = m.run(tend=TEND_PERT, nout=16)
        late = v[len(v) // 2:]
        np.savetxt(rf, [[phi, lo, hi, eps, late.mean(), late.std(), time.time() - t0]])
    return phi, lo, hi, eps, late.mean(), late.std(), time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phi", type=float, nargs="+", default=[0.7, 1.0, 1.3])
    ap.add_argument("--eps", type=float, default=0.1)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--central", type=float, nargs="*", default=[1.0],
                    help="phis with central differences; the others use one-sided +eps vs the base flame")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "e0", "sk_sensitivity.csv"))
    a = ap.parse_args()
    bands = list(zip(EDGES[:-1], EDGES[1:])) + [(0.0, 5000.0)]  # last = all bands (sum check)
    os.makedirs(CACHE, exist_ok=True)
    res = {}
    with ProcessPoolExecutor(a.workers) as ex:  # baselines first (perturbed runs restart from them)
        for r in ex.map(flame_speed, [(phi, 0.0, 0.0, 0.0) for phi in a.phi]):
            res[r[:4]] = r[4:6]
            print("phi %.2f base S_L %.3f cm/s (+-%.3f) %.0f s" % (r[0], 100 * r[4], 100 * r[5], r[6]), flush=True)
    jobs = [(phi, lo, hi, s * a.eps) for phi in a.phi for lo, hi in bands
            for s in ((+1, -1) if phi in a.central else (+1,))]
    with ProcessPoolExecutor(a.workers) as ex:
        for r in ex.map(flame_speed, jobs):
            phi, lo, hi, eps, SL, sd, wall = r
            res[(phi, lo, hi, eps)] = (SL, sd)
            print("phi %.2f band %4.0f-%4.0f eps %+.2f  S_L %.3f cm/s (+-%.3f)  %.0f s" %
                  (phi, lo, hi, eps, 100 * SL, 100 * sd, wall), flush=True)
    rows = []
    for phi in a.phi:
        SL0 = res[(phi, 0.0, 0.0, 0.0)][0]
        for lo, hi in bands:
            Sp, sp = res[(phi, lo, hi, a.eps)]
            if (phi, lo, hi, -a.eps) in res:
                Sm, sm = res[(phi, lo, hi, -a.eps)]
                sk = (np.log(Sp) - np.log(Sm)) / (2 * a.eps)
                err = np.hypot(sp / Sp, sm / Sm) / (2 * a.eps)
            else:  # one-sided
                Sm, sm = SL0, res[(phi, 0.0, 0.0, 0.0)][1]
                sk = (np.log(Sp) - np.log(SL0)) / a.eps
                err = np.hypot(sp / Sp, sm / SL0) / a.eps
            rows.append((phi, lo, hi, sk, err, Sp, Sm, SL0))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    np.savetxt(a.out, np.array(rows), delimiter=",", comments="", fmt="%.6g",
               header="phi,band_lo,band_hi,s_k,s_k_noise,SL_plus,SL_minus,SL_base")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
