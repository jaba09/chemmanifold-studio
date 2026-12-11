#!/usr/bin/env python3
"""COVLOOP gate G0c: one-step reaction rates and heat release of MoE models against ARC22 on CFD cell states.

  python scripts/33_moe_onestep_cells.py MODEL_DIR [MODEL_DIR ...] --cells caseB.npz caseA.npz [--dt DT] [--np 8]
                                         [--out g0c.json]

Why: G0b (closed-loop T over 1 ms from cell states) misses wrong one-step rates, because burnt-gas T barely
moves in 1 ms. In a CFD run the one-step rates set heat release, dilatation and the front position directly
(Case B with ignmix_s0: 42 % of the ARC22 heat release at step 1, reversed major reactions in the preheat
zone, front moved > 1 mm in 1 ms; the userChemStep coupling reproduces the offline model to 3e-11).

Cells npz (cells_to_npz.py or equivalent): T (N,), Y (N, 22), species; optional p, V (or mass = rho V), dt.
The cells are test states only. For every cell with T >= --T-min the ARC22 kernel (general_sampling.label_arc,
BDF) and each model (CPUFastMoE.step, element projection) advance Y over dt at constant (h, p);
RR = rho (Y(dt) - Y0) / dt [kg/m3/s] and HRR = -sum_i hf_i RR_i [W/m3] with hf_i the 298.15 K formation
enthalpy of the skel43 species (the same convention as the solver's Qdot). ARC22 rates are computed once per
file and shared by all models.
Reported per model and file: HRR integral ratio MoE/ARC22 (volume-weighted when V or mass is given, else by
cell), the same ratio per T band, per-cell HRR relative error (median, p90) in flame cells (1200-2100 K), and
for O2, H2O, CO2, CO, CH4, OH, H, NO the median relative RR error and the sign agreement in flame cells.
"""
import argparse, json, os, sys
from multiprocessing import Pool
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs
from chemmanifold.moe import CPUFastMoE

SPECIES_OUT = ("O2", "H2O", "CO2", "CO", "CH4", "OH", "H", "NO")
BANDS = ((450, 1000), (1000, 1500), (1500, 1900), (1900, 2100), (2100, 3000))
FLAME = (1200.0, 2100.0)
_W = {}


def _arc(args):
    T, Y, dt = args
    if "arc" not in _W:
        _W["arc"] = gs.ARC()
    try:
        r = gs.label_arc(_W["arc"], T, Y, [dt])
    except Exception:
        return None
    return None if r[0] is None else r[1][0]


def element_matrix(gas, idx):
    A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx]
                  for e in range(gas.n_elements)])
    return A[np.abs(A).sum(1) > 0]


def rel(a, b, scale):
    return np.abs(a - b) / (np.abs(b) + scale)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("models", nargs="+")
    ap.add_argument("--cells", nargs="+", required=True)
    ap.add_argument("--dt", type=float, help="chemistry dt [s]; default the file's own dt, else 1e-5")
    ap.add_argument("--T-min", type=float, default=450.0)
    ap.add_argument("--np", type=int, default=8)
    ap.add_argument("--out")
    a = ap.parse_args()
    gas = ct.Solution(gs.SKEL)
    out = {}
    for cf in a.cells:
        d = np.load(cf, allow_pickle=True)
        sp = [str(s) for s in d["species"]]
        idx = [gas.species_index(s) for s in sp]
        gas.TP = 298.15, ct.one_atm
        hf = gas.standard_enthalpies_RT[idx] * ct.gas_constant * 298.15 / gas.molecular_weights[idx]   # J/kg
        A = element_matrix(gas, idx)
        T, Y = d["T"], np.maximum(d["Y"], 0.0)
        p = d["p"] if "p" in d.files else np.full(len(T), ct.one_atm)
        if a.dt:
            dt = np.full(len(T), a.dt)
        elif "dt" in d.files:
            dt = np.asarray(d["dt"], float)
        else:
            dt = np.full(len(T), 1e-5)
        act = np.where(T >= a.T_min)[0]
        rho = np.empty(len(act))
        y = np.zeros(gas.n_species)
        for j, i in enumerate(act):
            y[:] = 0.0; y[idx] = Y[i]; gas.TPY = T[i], p[i], y; rho[j] = gas.density
        if "V" in d.files:
            V = d["V"][act]
        elif "mass" in d.files:
            V = d["mass"][act] / rho
        else:
            V = np.ones(len(act))
        with Pool(a.np) as pool:
            ra = pool.map(_arc, [(T[i], Y[i], dt[i]) for i in act], chunksize=32)
        ok = np.array([r is not None for r in ra])
        Ya = np.array([r if r is not None else Y[i] for r, i in zip(ra, act)])
        Ta, Ya0, dta, rho_ = T[act], Y[act], dt[act], rho
        RRa = rho_[:, None] * (Ya - Ya0) / dta[:, None]
        Qa = -(RRa * hf).sum(1)
        fl = ok & (Ta >= FLAME[0]) & (Ta < FLAME[1])
        name = os.path.basename(cf)
        print(f"[g0c] {name}: {len(act)} active cells (T >= {a.T_min:g} K), {(~ok).sum()} ARC22 failures, "
              f"dt {np.median(dta):.3g} s, ARC22 HRR integral {(Qa[ok] * V[ok]).sum():.4g}, flame cells {fl.sum()}", flush=True)
        for md in a.models:
            fast = CPUFastMoE.load(os.path.join(md, "moe.npz"))
            Ym, fb = fast.step(Ta, Ya0, dta, A=A)
            RRm = rho_[:, None] * (Ym - Ya0) / dta[:, None]
            Qm = -(RRm * hf).sum(1)
            res = {"hrr_ratio": float((Qm[ok] * V[ok]).sum() / (Qa[ok] * V[ok]).sum()),
                   "gate_share": float(fb[ok].mean())}
            for lo, hi in BANDS:
                m = ok & (Ta >= lo) & (Ta < hi)
                res[f"hrr_{lo}_{hi}"] = {"moe": float((Qm[m] * V[m]).sum()), "arc": float((Qa[m] * V[m]).sum())}
            e = rel(Qm[fl], Qa[fl], 1e-3 * np.abs(Qa[fl]).max())
            res["flame_hrr_rel_med"], res["flame_hrr_rel_p90"] = float(np.median(e)), float(np.percentile(e, 90))
            for s in SPECIES_OUT:
                k = sp.index(s); x, r_ = RRm[fl, k], RRa[fl, k]
                res[f"{s}_rel_med"] = float(np.median(rel(x, r_, 1e-3 * np.abs(r_).max())))
                res[f"{s}_sign"] = float(np.mean(np.sign(x) == np.sign(r_)))
            out.setdefault(md, {})[name] = res
            pre = res["hrr_450_1000"]
            print(f"  {os.path.basename(md.rstrip('/'))} [{name}]: HRR MoE/ARC {res['hrr_ratio']:.3f}; preheat 450-1000 K "
                  f"{pre['moe']:.3g} vs {pre['arc']:.3g}; flame HRR rel med {res['flame_hrr_rel_med']:.2f} "
                  f"p90 {res['flame_hrr_rel_p90']:.2f}; O2 {res['O2_rel_med']:.2f} CO2 {res['CO2_rel_med']:.2f} "
                  f"H2O {res['H2O_rel_med']:.2f} CO {res['CO_rel_med']:.2f}; sign OH {res['OH_sign']:.2f} H {res['H_sign']:.2f}; "
                  f"gate {100 * res['gate_share']:.1f} %", flush=True)
    if a.out:
        with open(a.out, "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
