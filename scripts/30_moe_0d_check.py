#!/usr/bin/env python3
"""COVLOOP gate G0 (0D part): closed-loop MoE rollouts against the ARC22 kernel for homogeneous CH4/air ignition.

  python scripts/30_moe_0d_check.py MODEL_DIR [MODEL_DIR ...] [--dt 1e-5] [--t-end 0.03] [--out results.json]
Cases: phi 0.7 / 1.0 / 1.4 x T0 1100 / 1300 / 1500 K, 1 atm, constant h and p. The model is stepped on its own
output (pure surrogate, trust gate recorded but not acted on; element projection; T from h0 with NASA-7) and
compared with the ARC22 kernel integrated over the same time. Ignition = first time T > T0 + 400 K.
Reports per case: tau_ref, tau_model, error %, T MAE over the run, share of steps the trust gate would flag.
G0 target: |tau error| < 5 %.
"""
import argparse, json, os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
import cantera as ct
import torch
from chemmanifold import general_sampling as gs
from chemmanifold.moe import CPUFastMoE, RolloutThermo
from scipy.integrate import solve_ivp


def tau(t, T, T0):
    i = np.where(T > T0 + 400.0)[0]
    return float(t[i[0]]) if len(i) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("models", nargs="+")
    ap.add_argument("--dt", type=float, default=1e-5)
    ap.add_argument("--t-end", type=float, default=0.03)
    ap.add_argument("--phis", type=float, nargs="+", default=[0.7, 1.0, 1.4])
    ap.add_argument("--T0", type=float, nargs="+", default=[1100.0, 1300.0, 1500.0])
    ap.add_argument("--out")
    ap.add_argument("--route-induction", action="store_true",
                    help="hybrid: steps from states with T > 900 K and Y_CO + Y_CO2 < 0.01 use ARC22, not the model")
    ap.add_argument("--ensemble", action="store_true", help="one surrogate: mean of the models' new states each step")
    a = ap.parse_args()
    arc = gs.ARC()
    gas = ct.Solution(gs.SKEL)
    sp = arc.ode
    idx = [gas.species_index(s) for s in sp]
    W, A = None, None
    n = int(round(a.t_end / a.dt))
    t = a.dt * np.arange(1, n + 1)
    res = {}
    cases = [(p, T0) for p in a.phis for T0 in a.T0]
    refs = {}
    for p, T0 in cases:
        gas.set_equivalence_ratio(p, "CH4", gs.AIR); gas.TP = T0, gs.P0
        Y0 = gas.Y[idx]; Y0 = Y0 / Y0.sum()
        sol = solve_ivp(lambda _, y: arc.rhs(y), (0.0, t[-1]), np.append(Y0, T0), method="BDF", t_eval=t,
                        rtol=1e-8, atol=1e-14)
        refs[(p, T0)] = (Y0, sol.y[22])
    groups = [a.models] if a.ensemble else [[m] for m in a.models]
    for grp in groups:
        mdir = grp[0] if len(grp) == 1 else "ensemble(" + ",".join(os.path.basename(m.rstrip("/")) for m in grp) + ")"
        fasts = [CPUFastMoE.load(os.path.join(m, "moe.npz")) for m in grp]
        for m in grp:
            species = json.load(open(os.path.join(m, "moe.json")))["species"]
            assert species == sp, "model species differ from ARC22 order"
        th = RolloutThermo(species, gs.SKEL)
        A = th.proj.A.numpy()
        rows = []
        for p, T0 in cases:
            Y0, Tref = refs[(p, T0)]
            Y = Y0[None].copy(); T = np.array([T0])
            h0 = th.nasa.enthalpy(torch.as_tensor(Y), torch.as_tensor(T))
            Ts, fbs = [], []
            iCO, iCO2 = sp.index("CO"), sp.index("CO2")
            n_di = 0
            for _ in range(n):
                if a.route_induction and T[0] > 900.0 and Y[0, iCO] + Y[0, iCO2] < 0.01:
                    sol = solve_ivp(lambda _, y: arc.rhs(y), (0.0, a.dt), np.append(Y[0], T[0]), method="BDF",
                                    rtol=1e-8, atol=1e-14)
                    Y = np.clip(sol.y[:22, -1], 0.0, None)[None]
                    T = th.nasa(torch.as_tensor(Y), h0, torch.as_tensor(T)).numpy()
                    Ts.append(T[0]); fbs.append(1.0); n_di += 1
                    continue
                outs = [f.step(T, Y, np.array([a.dt]), A=A) for f in fasts]
                Y = np.mean([o[0] for o in outs], axis=0)
                fb = np.max([o[1] for o in outs], axis=0)
                T = th.nasa(torch.as_tensor(Y), h0, torch.as_tensor(T)).numpy()
                Ts.append(T[0]); fbs.append(fb[0])
            Ts = np.array(Ts)
            tr, tm = tau(t, Tref, T0), tau(t, Ts, T0)
            err = None if tr is None or tm is None else 100.0 * (tm - tr) / tr
            rows.append({"phi": p, "T0": T0, "tau_ref_ms": tr and 1e3 * tr, "tau_model_ms": tm and 1e3 * tm,
                         "err_pct": err, "T_mae": float(np.abs(Ts - Tref).mean()),
                         "gate_share": float(np.mean(fbs)), "di_share": n_di / n})
            print(f"{os.path.basename(mdir.rstrip('/'))} phi {p} T0 {T0:.0f}: tau ref "
                  f"{'-' if tr is None else f'{1e3*tr:.2f}'} ms, model {'-' if tm is None else f'{1e3*tm:.2f}'} ms"
                  f"{'' if err is None else f' ({err:+.0f} %)'}, T MAE {rows[-1]['T_mae']:.0f} K, "
                  f"gate {rows[-1]['gate_share']:.2f}", flush=True)
        ok = all((r["tau_ref_ms"] is None and r["tau_model_ms"] is None) or
                 (r["err_pct"] is not None and abs(r["err_pct"]) < 5) for r in rows)
        print(f"{mdir}: G0 0D {'PASS' if ok else 'FAIL'}")
        res[mdir] = {"rows": rows, "pass": ok}
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
