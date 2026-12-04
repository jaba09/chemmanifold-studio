#!/usr/bin/env python3
"""G0b: closed-loop 0D rollouts of the MoE from states that occur in the CFD (COVLOOP model selection).

The 0D ignition test (scripts/30) probes slow induction states, which never occur in the burner flames (all cells
above 900 K already have Y_CO + Y_CO2 >= 0.022, 2026-12-03). This test starts constant-h, p 0D rollouts from CFD
cell states instead (cells.npz from openfoam/covloop/cells_to_npz.py, used ONLY as test starting states, never as
training data) and compares the pure surrogate with ARC22 after every step.

  python scripts/32_moe_cell_rollout.py MODEL_DIR [MODEL_DIR ...] --cells caseB.npz caseA.npz [--n 400]
      [--dt 1e-5] [--steps 100] [--ensemble] [--out g0b.json]
Cells are drawn stratified in T (10 equal-count bins above --T-min). Reports per model: T MAE over the rollout,
|T error| at the end (median / p95), median |log10| error at the end for CO, NO, OH, CH4, and trust-gate share.
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from multiprocessing import Pool
import numpy as np
import torch
import cantera as ct
from chemmanifold import general_sampling as gs
from chemmanifold.moe import CPUFastMoE, RolloutThermo

_ARC = _GAS = None


def _ref(args):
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
    ap.add_argument("models", nargs="+")
    ap.add_argument("--cells", nargs="+", required=True)
    ap.add_argument("--n", type=int, default=400, help="cells per file")
    ap.add_argument("--T-min", type=float, default=450.0)
    ap.add_argument("--dt", type=float, default=1e-5)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--ensemble", action="store_true")
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--out")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    sp = gs.ARC().ode
    T0, Y0, src = [], [], []
    for f in a.cells:
        D = np.load(f, allow_pickle=True)
        assert [str(s) for s in D["species"]] == sp, f"{f}: species order differs from ARC22"
        hot = np.where(D["T"] > a.T_min)[0]
        bins = np.array_split(hot[np.argsort(D["T"][hot])], 10)
        pick = np.concatenate([rng.choice(b, min(len(b), a.n // 10), replace=False) for b in bins if len(b)])
        T0.append(D["T"][pick]); Y0.append(D["Y"][pick]); src += [os.path.basename(f)] * len(pick)
    T0, Y0, src = np.concatenate(T0), np.concatenate(Y0), np.array(src)
    with Pool(a.np) as pool:
        refs = pool.map(_ref, [(T0[i], Y0[i], a.dt, a.steps) for i in range(len(T0))], chunksize=4)
    ok = np.array([r is not None for r in refs])
    T0, Y0, src = T0[ok], Y0[ok], src[ok]
    Tref = np.array([r[0] for r in refs if r is not None]); Yref = np.array([r[1] for r in refs if r is not None])
    print(f"[g0b] {len(T0)} cell states ({', '.join(f'{s}: {(src == s).sum()}' for s in np.unique(src))}), "
          f"{a.steps} steps of {a.dt:g} s", flush=True)
    keys = [k for k in ("CO", "NO", "OH", "CH4") if k in sp]
    groups = [a.models] if a.ensemble else [[m] for m in a.models]
    res = {}
    for grp in groups:
        name = grp[0] if len(grp) == 1 else "ensemble(" + ",".join(os.path.basename(m.rstrip("/")) for m in grp) + ")"
        fasts = [CPUFastMoE.load(os.path.join(m, "moe.npz")) for m in grp]
        th = RolloutThermo(sp, gs.SKEL)
        A = th.proj.A.numpy()
        T, Y = T0.copy(), Y0.copy()
        h0 = th.nasa.enthalpy(torch.as_tensor(Y), torch.as_tensor(T))
        Ts, fb = [], np.zeros(len(T))
        dts = np.full(len(T), a.dt)
        for _ in range(a.steps):
            outs = [f.step(T, Y, dts, A=A) for f in fasts]
            Y = np.mean([o[0] for o in outs], axis=0)
            fb += np.max([o[1] for o in outs], axis=0)
            T = th.nasa(torch.as_tensor(Y), h0, torch.as_tensor(T)).numpy()
            Ts.append(T.copy())
        Ts = np.array(Ts).T
        row = {}
        for s in list(np.unique(src)) + ["all"]:
            m = np.ones(len(src), bool) if s == "all" else src == s
            eT = np.abs(Ts[m, -1] - Tref[m, -1])
            r = {"n": int(m.sum()), "T_mae": float(np.abs(Ts[m] - Tref[m]).mean()),
                 "T_end_med": float(np.median(eT)), "T_end_p95": float(np.percentile(eT, 95)),
                 "gate_share": float(fb[m].mean() / a.steps)}
            for k in keys:
                j = sp.index(k)
                r[f"log_{k}_med"] = float(np.median(np.abs(np.log10((Y[m, j] + 1e-12) / (Yref[m, -1, j] + 1e-12)))))
            row[s] = r
            print(f"{os.path.basename(name.rstrip('/'))} [{s}] n {r['n']}: T MAE {r['T_mae']:.1f} K, end |dT| med "
                  f"{r['T_end_med']:.1f} p95 {r['T_end_p95']:.1f} K, " +
                  ", ".join(f"|log {k}| {r[f'log_{k}_med']:.3f}" for k in keys) + f", gate {r['gate_share']:.3f}",
                  flush=True)
        res[name] = row
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
