#!/usr/bin/env python3
"""Long closed-loop reference segments for the MoE rollout loss (COVLOOP, induction accuracy).

The 24-step segments of scripts/26 cover <= 24 ms only at the largest dt and mostly flame states, so the closed-loop
loss never sees a slow radical build-up of ~100-1000 steps (iter0 G0: ignition 2-60x too early or never).
This draws start states from the PHYSICS pairs (general sampling, never CFD/DI data): a share from unburnt reactive
states (T > T_min_unburnt, Y_CO + Y_CO2 < co_max) and the rest from all states above T_min, then labels n steps of
ARC22 at one dt per segment (log-uniform in [dt_min, dt_max]).

  python scripts/31_long_segments.py general/pairs.npz OUT.npz [--n-seg 1500] [--steps 200] [--np 12]
Output has the same keys as segments.npz (T0, Y0, dt, Tref (M,n), Yref (M,n,22), species, family).
"""
import argparse, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from multiprocessing import Pool
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs

_ARC = _GAS = None


def _segment(args):
    global _ARC, _GAS
    if _ARC is None:
        _ARC, _GAS = gs.ARC(), ct.Solution(gs.SKEL)
    T, Y, dt, n = args
    try:
        Ts, Ys = gs.label_segment(_ARC, T, Y, dt, n, _GAS)
    except Exception:
        return None
    return None if Ts is None or not np.all(np.isfinite(Ts)) else (Ts, Ys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pairs")
    ap.add_argument("out")
    ap.add_argument("--n-seg", type=int, default=1500)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--dt-min", type=float, default=1e-5)
    ap.add_argument("--dt-max", type=float, default=1e-4)
    ap.add_argument("--unburnt-share", type=float, default=0.6)
    ap.add_argument("--T-min", type=float, default=450.0)
    ap.add_argument("--T-min-unburnt", type=float, default=900.0)
    ap.add_argument("--co-max", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--np", type=int, default=8)
    a = ap.parse_args()
    D = np.load(a.pairs, allow_pickle=True)
    sp = [str(s) for s in D["species"]]
    T, Y, fam = D["T"], D["Y"], D["family"]
    co = Y[:, sp.index("CO")] + Y[:, sp.index("CO2")]
    rng = np.random.default_rng(a.seed)
    unb = np.where((T > a.T_min_unburnt) & (co < a.co_max))[0]
    allh = np.where(T > a.T_min)[0]
    nu = min(int(a.unburnt_share * a.n_seg), len(unb))
    pick = np.concatenate([rng.choice(unb, nu, replace=False), rng.choice(allh, a.n_seg - nu, replace=False)])
    sdt = 10 ** rng.uniform(np.log10(a.dt_min), np.log10(a.dt_max), len(pick))
    print(f"[long] {len(unb)} unburnt reactive candidates; {nu} + {a.n_seg - nu} segments x {a.steps} steps, "
          f"dt {a.dt_min:g}-{a.dt_max:g}", flush=True)
    t0 = time.time()
    with Pool(a.np) as pool:
        res = pool.map(_segment, [(T[i], Y[i], d, a.steps) for i, d in zip(pick, sdt)], chunksize=2)
    ok = [j for j, r in enumerate(res) if r is not None]
    Tref = np.array([res[j][0] for j in ok])
    ign = int(((Tref[:, -1] - T[pick[ok]]) > 400).sum())
    np.savez(a.out, species=np.array(sp), T0=T[pick[ok]], Y0=Y[pick[ok]], dt=sdt[ok], family=fam[pick[ok]],
             Tref=Tref, Yref=np.array([res[j][1] for j in ok]))
    print(f"[long] {len(ok)}/{len(pick)} segments in {time.time() - t0:.0f} s; {ign} rise > 400 K (ignite)")


if __name__ == "__main__":
    main()
