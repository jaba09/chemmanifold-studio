#!/usr/bin/env python3
"""COVLOOP: mass-weighted NO budget of a coupled CFD leg (MoE chemistry) against ARC22 one-step chemistry.

  python scripts/34_no_budget.py CASE_ASCII MODEL_DIR --times 0.052 0.055 0.058 0.06 [--pairs] [--np 4]
                                 [--leg CASE_DIR] [--depth 5e-5] [--out budget.json]

CASE_ASCII holds reconstructed ASCII time directories (T, p, the 22 ARC species, V in one of them; uniform/time for
deltaT). For every cell with T >= --T-min at each time, the NO and NO2 source over one flow step dt is computed
  (a) with the MoE (CPUFastMoE.step, element projection; the same step the plug-in takes; for comma-separated
      model dirs the mean of the members' projected Y, as the plug-in's `blend mean` ensemble; E11: a member dir
      without moe.npz is loaded as an ANNBENCH net, chemmanifold.annbench.BenchSurrogate.step), and
  (b) with the ARC22 kernel (BDF at the cell's pressure, element projection),
and summed mass-weighted: S = sum(rho V dY/dt) [kg/s], reported per metre of depth (2D case: / --depth).
The shadow DI rows sample a few cells per (T, Z) bin, so their NO ratio is not mass-weighted; this budget is.
With --leg (the run directory, for its postProcessing monitors) the outlet NO flux is added:
  F_out = (flow-weighted mean NO at the outlet) * (outlet mass flow), and with --pairs (times given in pairs
  t, t + dt_save) the change of the domain NO mass between the two saves, so that dM/dt = S_MoE - F_out can be checked.
With --nox DIRS (E6) the MoE step is followed by the plug-in's N-species override (chemmanifold.moe.nox_override, the
numpy twin of cme_nox_apply: mean rate of the NOx members for NO, NO2, N2O, HCN; N2 closes the N balance).
Per time it also reports the median over hot cells (T > 1500 K) of |dNO_model - dNO_arc| / |dNO_arc| (one-step NO
increment relative error, E6-d).
Comparison data only; nothing here is a training pair.
"""
import argparse, glob, json, os, re, sys
from multiprocessing import get_context
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
import cantera as ct
from scipy.integrate import solve_ivp
from chemmanifold import general_sampling as gs
from chemmanifold.moe import CPUFastMoE, nox_override

_W = {}


def read_field(path):
    s = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    if m:
        n = int(m.group(1))
        return np.array(s[m.end():].split(None, n)[:n], float)
    u = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", s)
    return float(u.group(1))


def _arc(args):
    T, Y, p, dt = args
    if "arc" not in _W:
        _W["arc"] = gs.ARC()
    arc = _W["arc"]
    try:
        sol = solve_ivp(lambda t, z: arc.rhs(z, p), (0.0, dt), np.append(Y, T), method="BDF", rtol=1e-8, atol=1e-14)
        if not sol.success:
            return None
        return arc.project(np.maximum(sol.y[:22, -1], 0.0), arc.elements(Y))
    except Exception:
        return None


def monitor(leg, name, t, col):
    files = sorted(glob.glob(f"{leg}/postProcessing/{name}/*/surfaceFieldValue*.dat"), key=os.path.getmtime)
    rows = {}
    for f in files:
        a = np.loadtxt(f, comments="#", ndmin=2)
        if not len(a):
            continue
        for k in [k for k in rows if k >= a[0, 0] - 1e-15]:
            del rows[k]
        rows.update({r[0]: r[col] for r in a})
    d = np.array(sorted(rows.items()))
    d = d[d[:, 0] <= t + 1e-12]
    return float(d[-1, 1]) if len(d) else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("model", help="MoE model dir, or several comma-separated: a mean-blend ensemble (mean of projected Y)")
    ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--leg", help="run directory with postProcessing (outlet monitors)")
    ap.add_argument("--pairs", action="store_true", help="times come in pairs (t, t + save interval) for dM/dt")
    ap.add_argument("--depth", type=float, default=5e-5, help="cell depth of the 2D case [m]; for a 5 degree wedge "
                    "use 5/360 (sums become kg/s over the full 360 degrees)")
    ap.add_argument("--flow-mon", default="flowRatePatch(name=outlet)",
                    help="outlet mass-flow monitor(s), comma-separated (column 1 of surfaceFieldValue.dat)")
    ap.add_argument("--nox-mon", default="outletNOxMean", help="flow-weighted outlet NO/NO2 monitor(s), comma-separated, "
                    "in the same order as --flow-mon")
    ap.add_argument("--no-col", type=int, default=1, help="column of NO in the --nox-mon files (NO2 = next column)")
    ap.add_argument("--V", help="cell volume field file (default: V in one of the time directories)")
    ap.add_argument("--T-min", type=float, default=450.0)
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--nox", help="E6: NOx override model dirs, comma-separated (mean rate)")
    ap.add_argument("--out")
    a = ap.parse_args()
    arc = gs.ARC()
    sp = list(arc.ode)
    gas = ct.Solution(gs.SKEL)
    idx = [gas.species_index(s) for s in sp]
    A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx]
                  for e in range(gas.n_elements)])
    A = A[np.abs(A).sum(1) > 0]
    if a.V:
        V = read_field(a.V)
    else:
        vdir = [d for d in a.times + sorted(os.listdir(a.case)) if os.path.exists(f"{a.case}/{d}/V")]
        V = read_field(f"{a.case}/{vdir[0]}/V")
    def member(m):   # E11: a member without moe.npz is an ANNBENCH net (bench.pt, chemmanifold.annbench), same step()
        if os.path.exists(os.path.join(m, "moe.npz")):
            return CPUFastMoE.load(os.path.join(m, "moe.npz"))
        from chemmanifold.annbench import BenchSurrogate
        return BenchSurrogate.load(m)
    fast = [member(m) for m in a.model.split(",")]
    nox = [CPUFastMoE.load(os.path.join(m, "moe.npz")) for m in a.nox.split(",")] if a.nox else None
    kNO, kNO2 = sp.index("NO"), sp.index("NO2")
    res = {}
    for t in a.times:
        d = f"{a.case}/{t}"
        T = read_field(f"{d}/T")
        p = read_field(f"{d}/p")
        p = np.full(len(T), p) if np.isscalar(p) else p
        Y = np.stack([read_field(f"{d}/{s}") if os.path.exists(f"{d}/{s}") else np.zeros(len(T)) for s in sp], 1)
        Y = np.maximum(Y, 0.0)
        dt = float(re.search(r"\bdeltaT\s+([0-9eE+.\-]+);", open(f"{d}/uniform/time").read()).group(1))
        rho = np.empty(len(T))
        y = np.zeros(gas.n_species)
        for j in range(len(T)):
            y[:] = 0.0
            y[idx] = Y[j]
            gas.TPY = T[j], p[j], y
            rho[j] = gas.density
        mass_NO = float((rho * V * Y[:, kNO]).sum()) / a.depth
        act = np.where(T >= a.T_min)[0]
        Ym = np.mean([f.step(T[act], Y[act], np.full(len(act), dt), A=A)[0] for f in fast], 0)
        if nox:
            Ym = nox_override(nox, A, sp, Y[act], T[act], np.full(len(act), dt), Ym, T_freeze=a.T_min)
        with get_context("fork").Pool(a.np) as pool:
            ra = pool.map(_arc, [(T[i], Y[i], p[i], dt) for i in act], chunksize=64)
        ok = np.array([r is not None for r in ra])
        Ya = np.array([r if r is not None else Y[i] for r, i in zip(ra, act)])
        w = rho[act] * V[act] / dt / a.depth
        hot = T[act] > 1500.0
        r = {"dt": dt, "cells": int(len(act)), "arc_failures": int((~ok).sum()), "mass_NO_kg_per_m": mass_NO}
        for name, k in (("NO", kNO), ("NO2", kNO2)):
            sm = w * (Ym[:, k] - Y[act, k])
            sa = w * (Ya[:, k] - Y[act, k])
            r[f"S_{name}_moe"] = float(sm[ok].sum())
            r[f"S_{name}_arc"] = float(sa[ok].sum())
            r[f"S_{name}_moe_hot"] = float(sm[ok & hot].sum())
            r[f"S_{name}_arc_hot"] = float(sa[ok & hot].sum())
        dm, da = Ym[:, kNO] - Y[act, kNO], Ya[:, kNO] - Y[act, kNO]
        hh = ok & hot & (np.abs(da) > 0)
        r["NO_relerr_hot_median"] = float(np.median(np.abs(dm[hh] - da[hh]) / np.abs(da[hh]))) if hh.any() else float("nan")
        r["n_hot"] = int(hh.sum())
        for kk in ("moe", "arc", "moe_hot", "arc_hot"):   # NOx as NO-equivalent mass (NO2 * 30/46)
            r[f"S_NOx_{kk}"] = r[f"S_NO_{kk}"] + r[f"S_NO2_{kk}"] * 30.006 / 46.005
        if a.leg:
            tt = float(t)
            r["outlet_mass_flow_kg_s_per_m"] = r["F_NO_out"] = r["F_NO2_out"] = 0.0
            for fm, nm in zip(a.flow_mon.split(","), a.nox_mon.split(",")):
                mdot = abs(monitor(a.leg, fm, tt, 1)) / a.depth       # outflow (phi > 0 out of the domain)
                r["outlet_mass_flow_kg_s_per_m"] += mdot
                r["F_NO_out"] += monitor(a.leg, nm, tt, a.no_col) * mdot
                r["F_NO2_out"] += monitor(a.leg, nm, tt, a.no_col + 1) * mdot
        res[t] = r
        print(f"t={float(t)*1e3:.2f} ms: NO source MoE {r['S_NO_moe']:.3e} vs ARC22 {r['S_NO_arc']:.3e} kg/s/m "
              f"(ratio {r['S_NO_moe']/r['S_NO_arc']:.3f}; T>1500 K {r['S_NO_moe_hot']/r['S_NO_arc_hot']:.3f}); "
              f"NO2 {r['S_NO2_moe']:.2e} vs {r['S_NO2_arc']:.2e}; NOx(NO-eq) ratio {r['S_NOx_moe']/r['S_NOx_arc']:.3f}; domain NO {mass_NO:.3e} kg/m"
              + (f"; outlet NO flux {r['F_NO_out']:.3e} kg/s/m" if a.leg else ""), flush=True)
    if a.pairs:
        ts = a.times
        for t0, t1 in zip(ts[0::2], ts[1::2]):
            dM = (res[t1]["mass_NO_kg_per_m"] - res[t0]["mass_NO_kg_per_m"]) / (float(t1) - float(t0))
            src = 0.5 * (res[t0]["S_NO_moe"] + res[t1]["S_NO_moe"])
            out = 0.5 * (res[t0].get("F_NO_out", np.nan) + res[t1].get("F_NO_out", np.nan))
            res[f"{t0}-{t1}"] = {"dM_dt": dM, "S_NO_moe_mean": src, "F_NO_out_mean": out}
            print(f"  {float(t0)*1e3:.2f}-{float(t1)*1e3:.2f} ms: dM_NO/dt {dM:.3e}, MoE source {src:.3e}, outlet flux {out:.3e}, "
                  f"residual {dM - src + out:+.2e} kg/s/m")
    if a.out:
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
