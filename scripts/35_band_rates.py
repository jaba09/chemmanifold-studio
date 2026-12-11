#!/usr/bin/env python3
"""COVLOOP: one-step heat release and species rates by temperature band, MoE (or mean ensemble) vs ARC22, on the
saved fields of a coupled CFD leg.

  python scripts/35_band_rates.py FIELD_DIR MODEL_DIR[,MODEL_DIR...] [--V V_FILE] [--np 3] [--label NAME] [--out x.json]

FIELD_DIR is one ASCII time directory (T, p, the 22 ARC species, uniform/time for deltaT; V there or via --V).
Every cell with T >= 450 K is advanced over the flow step dt by the ARC22 kernel (BDF at the cell's pressure, element
projection; as scripts/34) and by the model (CPUFastMoE.step with element projection; comma-separated dirs = mean of
the members' projected Y, as the plug-in's blend mean). Per band (450-1000, 1000-1500, 1500-1900, >1900 K) the
volume integrals of HRR = -sum hf_i RR_i (298.15 K formation enthalpies, as the solver's Qdot) and of RR for
CH4 O2 CO CO2 H2O OH H CH2O NO are printed (W/m and kg/s/m per metre of depth), MoE / ARC22.
Why: legs with NOx-loss members drift downstream although their integrated HRR is near 1 (ens_mix8, nox_s1); this
locates the band where the one-step chemistry differs.
"""
import argparse, json, os, re, sys
from multiprocessing import get_context
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs
from chemmanifold.moe import CPUFastMoE
import importlib.util
_s = importlib.util.spec_from_file_location("nob", os.path.join(ROOT, "scripts", "34_no_budget.py"))
nob = importlib.util.module_from_spec(_s)
sys.modules["nob"] = nob            # pool workers pickle nob._arc by module name
_s.loader.exec_module(nob)

BANDS = ((450, 1000), (1000, 1500), (1500, 1900), (1900, 4000))
SPECIES = ("CH4", "O2", "CO", "CO2", "H2O", "OH", "H", "CH2O", "NO")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fields")
    ap.add_argument("model")
    ap.add_argument("--V")
    ap.add_argument("--depth", type=float, default=5e-5)
    ap.add_argument("--np", type=int, default=3)
    ap.add_argument("--label")
    ap.add_argument("--out")
    a = ap.parse_args()
    arc = gs.ARC()
    sp = list(arc.ode)
    gas = ct.Solution(gs.SKEL)
    idx = [gas.species_index(s) for s in sp]
    A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx]
                  for e in range(gas.n_elements)])
    A = A[np.abs(A).sum(1) > 0]
    gas.TP = 298.15, ct.one_atm
    hf = gas.standard_enthalpies_RT[idx] * ct.gas_constant * 298.15 / gas.molecular_weights[idx]
    d = a.fields
    T = nob.read_field(f"{d}/T")
    p = nob.read_field(f"{d}/p")
    p = np.full(len(T), p) if np.isscalar(p) else p
    Y = np.maximum(np.stack([nob.read_field(f"{d}/{s}") if os.path.exists(f"{d}/{s}") else np.zeros(len(T)) for s in sp], 1), 0.0)
    V = nob.read_field(a.V or f"{d}/V")
    dt = float(re.search(r"\bdeltaT\s+([0-9eE+.\-]+);", open(f"{d}/uniform/time").read()).group(1))
    act = np.where(T >= 450.0)[0]
    rho = np.empty(len(act))
    y = np.zeros(gas.n_species)
    for j, i in enumerate(act):
        y[:] = 0.0
        y[idx] = Y[i]
        gas.TPY = T[i], p[i], y
        rho[j] = gas.density
    fast = [CPUFastMoE.load(os.path.join(m, "moe.npz")) for m in a.model.split(",")]
    Ym = np.mean([f.step(T[act], Y[act], np.full(len(act), dt), A=A)[0] for f in fast], 0)
    with get_context("fork").Pool(a.np) as pool:
        ra = pool.map(nob._arc, [(T[i], Y[i], p[i], dt) for i in act], chunksize=64)
    ok = np.array([r is not None for r in ra])
    Ya = np.array([r if r is not None else Y[i] for r, i in zip(ra, act)])
    w = (rho * V[act] / dt / a.depth)[:, None]
    Rm, Ra = w * (Ym - Y[act]), w * (Ya - Y[act])          # kg/s per m of depth, per cell
    Qm, Qa = -(Rm * hf).sum(1), -(Ra * hf).sum(1)          # W/m per cell
    Ta = T[act]
    lab = a.label or os.path.basename(os.path.dirname(os.path.abspath(d)))
    res = {"label": lab, "dt": dt, "cells": int(len(act)), "arc_failures": int((~ok).sum()), "bands": {}}
    print(f"[{lab}] {len(act)} cells (T >= 450 K), {(~ok).sum()} ARC22 failures, dt {dt:.3g} s; "
          f"total HRR MoE/ARC22 {Qm[ok].sum() / Qa[ok].sum():.3f}")
    for lo, hi in BANDS:
        m = ok & (Ta >= lo) & (Ta < hi)
        b = {"cells": int(m.sum()), "HRR_moe": float(Qm[m].sum()), "HRR_arc": float(Qa[m].sum())}
        for s in SPECIES:
            k = sp.index(s)
            b[f"{s}_moe"], b[f"{s}_arc"] = float(Rm[m, k].sum()), float(Ra[m, k].sum())
        res["bands"][f"{lo}-{hi}"] = b
        r = lambda x, y: x / y if y != 0 else float("nan")
        print(f"  {lo}-{hi} K ({m.sum()} cells): HRR {b['HRR_moe']:.4g} vs {b['HRR_arc']:.4g} W/m "
              f"({r(b['HRR_moe'], b['HRR_arc']):.3f}); "
              + " ".join(f"{s} {r(b[f'{s}_moe'], b[f'{s}_arc']):.2f}" for s in SPECIES), flush=True)
    if a.out:
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
