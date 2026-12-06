#!/usr/bin/env python3
"""COVLOOP coverage C, C_data (on a model's own legs) and C_ref (on fixed ARC22 DI snapshots), roadmap s. 5.3.

  python scripts/36_coverage_eval.py --label iter4b --model DIR[,DIR...] \
      --ref B:FIELD_DIR:V_FILE[:dt] [--ref A:...] [--leg NAME:FIELD_DIR[,FIELD_DIR...]:V_FILE:shadow.npz ...] \
      [--cache-dir DIR] [--np 8] [--out coverage.json]

FIELD_DIR: an ASCII time directory with T, p and the 22 ARC species (uniform/time for the flow dt unless given).
Model: one MoE dir or several (comma-separated) = the plug-in's mean ensemble; its OOD flag is the OR of the members'
trust gates (CPUFastMoE.step), as the C ensemble raises it.

C_ref  (fixed denominator): every reacting cell of a fixed ARC22 snapshot is a one-step check: model (ensemble mean,
       element projection) against the ARC22 kernel (BDF) over the snapshot dt, pass/fail with the shadow criteria
       of openfoam/covloop/shadow_to_npz.py. ARC22 results are cached per snapshot (--cache-dir).
C, C_data (moving target): cells of a saved leg of the model (mass = rho V, OOD recomputed) with that leg's shadow DI
       checks (shadow.npz from shadow_to_npz.py).
Bins, trust rule and reacting mask: chemmanifold.coverage (CoverageGrid, coverage, reacting_mask).
"""
import argparse, hashlib, importlib.util, json, os, re, sys
from multiprocessing import get_context
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
import cantera as ct
from chemmanifold import general_sampling as gs
from chemmanifold.coverage import CoverageGrid, coverage, reacting_mask
from chemmanifold.moe import CPUFastMoE


def _mod(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    sys.modules[name] = m
    s.loader.exec_module(m)
    return m


nob = _mod("nob", os.path.join(ROOT, "scripts", "34_no_budget.py"))
sh = _mod("sh2npz", os.path.join(ROOT, "openfoam", "covloop", "shadow_to_npz.py"))


def read_dir(d, sp, Vfile, dt=None):
    T = nob.read_field(f"{d}/T")
    p = nob.read_field(f"{d}/p")
    p = np.full(len(T), p) if np.isscalar(p) else p
    Y = np.maximum(np.stack([nob.read_field(f"{d}/{s}") if os.path.exists(f"{d}/{s}") else np.zeros(len(T)) for s in sp], 1), 0)
    V = nob.read_field(Vfile)
    if dt is None:
        dt = float(re.search(r"\bdeltaT\s+([0-9eE+.\-]+);", open(f"{d}/uniform/time").read()).group(1))
    return T, p, Y, V, dt


def density(gas, idx, T, p, Y):
    rho = np.empty(len(T))
    y = np.zeros(gas.n_species)
    for j in range(len(T)):
        y[:] = 0.0
        y[idx] = Y[j]
        gas.TPY = T[j], p[j], y
        rho[j] = gas.density
    return rho


def shadow_pass(sp, T0, Ts, Td, Y0, Ys, Yd):
    bad = np.abs(Ts - Td) > np.maximum(1.0, 0.3 * np.abs(Td - T0))
    for s, fl in sh.FLOORS.items():
        k = sp.index(s)
        bad |= np.abs(Ys[:, k] - Yd[:, k]) > np.maximum(fl, 0.3 * np.abs(Yd[:, k] - Y0[:, k]))
    return ~bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--ref", action="append", default=[], help="NAME:FIELD_DIR:V_FILE[:dt]")
    ap.add_argument("--leg", action="append", default=[], help="NAME:FIELD_DIR[,FIELD_DIR...]:V_FILE:SHADOW_NPZ")
    ap.add_argument("--cache-dir", default=".")
    ap.add_argument("--np", type=int, default=8)
    ap.add_argument("--max-cells", type=int, help="test only: random subset of the snapshot's cells")
    ap.add_argument("--out")
    a = ap.parse_args()
    arc = gs.ARC()
    sp = list(arc.ode)
    gas = ct.Solution(gs.SKEL)
    idx = [gas.species_index(s) for s in sp]
    A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx]
                  for e in range(gas.n_elements)])
    A = A[np.abs(A).sum(1) > 0]
    grid = CoverageGrid(gs.SKEL)
    members = [CPUFastMoE.load(os.path.join(m, "moe.npz")) for m in a.model.split(",")]

    def model_step(T, Y, dt):
        outs = [f.step(T, Y, np.full(len(T), dt), A=A) for f in members]
        Ym = np.mean([o[0] for o in outs], 0)
        ood = np.any([np.asarray(o[1], bool) for o in outs], 0)
        return Ym, ood

    def T_of(Y, T0, p, Ynew):
        """T after the step at constant (h, p) with the skel43 thermo (as the solver's T from h)."""
        out = np.empty(len(T0))
        y = np.zeros(gas.n_species)
        for j in range(len(T0)):
            y[:] = 0.0
            y[idx] = Y[j]
            gas.TPY = T0[j], p[j], y
            h = gas.enthalpy_mass
            y[:] = 0.0
            y[idx] = Ynew[j]
            gas.HPY = h, p[j], y
            out[j] = gas.T
        return out

    res = {"label": a.label, "model": a.model, "ref": {}, "legs": {}}
    for r in a.ref:
        f = r.split(":")
        name, d, Vf = f[0], f[1], f[2]
        dt = float(f[3]) if len(f) > 3 else None
        T, p, Y, V, dt = read_dir(d, sp, Vf, dt)
        rho = density(gas, idx, T, p, Y)
        Z, Tq, cc, dh = grid.coordinates(T, Y, species=sp)
        b, _ = grid.bin_index(Z, Tq, cc, dh)
        act = np.where(T >= 450.0)[0]
        if a.max_cells and len(act) > a.max_cells:
            act = np.sort(np.random.default_rng(0).choice(act, a.max_cells, replace=False))
        key = hashlib.md5(f"{os.path.abspath(d)}|{dt}|{len(act)}".encode()).hexdigest()[:10]
        cache = os.path.join(a.cache_dir, f"arc_ref_{name}_{key}.npz")
        if os.path.exists(cache):
            c = np.load(cache)
            Ya, ok = c["Ya"], c["ok"]
        else:
            with get_context("fork").Pool(a.np) as pool:
                ra = pool.map(nob._arc, [(T[i], Y[i], p[i], dt) for i in act], chunksize=64)
            ok = np.array([q is not None for q in ra])
            Ya = np.array([q if q is not None else Y[i] for q, i in zip(ra, act)])
            np.savez(cache, Ya=Ya, ok=ok)
        Ym, ood_act = model_step(T[act], Y[act], dt)
        Tm = T_of(Y[act], T[act], p[act], Ym)
        Td = T_of(Y[act], T[act], p[act], Ya)
        ps = shadow_pass(sp, T[act], Tm, Td, Y[act], Ym, Ya) & ok
        ood = np.zeros(len(T), bool)
        ood[act] = ood_act
        cells = {"bin": b, "mass": rho * V, "ood": ood, "reacting": reacting_mask(Tq, cc)}
        summ, _ = coverage(cells, {"bin": b[act], "pass": ps}, None)
        summ.update({"checks": int(len(act)), "check_fail": float(1 - ps.mean()), "dt": dt})
        # Mass-weighted one-step pass fraction over the cells the surrogate acts on (T >= 450 K): fixed denominator,
        # no per-bin threshold (C_ref's 10 % bin rule and 6-check minimum make it 0/1 on these snapshots).
        m_act = (rho * V)[act]
        summ["P_ref"] = float((m_act * ps).sum() / m_act.sum())
        for lo, hi in ((450, 1000), (1000, 1500), (1500, 1900), (1900, 4000)):
            sel = (T[act] >= lo) & (T[act] < hi)
            summ[f"P_ref_{lo}_{hi}"] = float((m_act[sel] * ps[sel]).sum() / max(m_act[sel].sum(), 1e-300))
        res["ref"][name] = summ
        print(f"[{a.label}] C_ref {name}: C {summ['C']:.4f} C_data {summ['C_data']:.4f} (one-step fail "
              f"{100 * summ['check_fail']:.1f} % of {len(act)} cells, dt {dt:.3g}; OOD mass {summ['mass_ood']:.3f}, "
              f"shadow-hole mass {summ['mass_shadow_fail']:.3f}); P_ref (mass-weighted one-step pass, T>=450 K) {summ['P_ref']:.4f}; "
              f"by band 450-1000/1000-1500/1500-1900/>1900: " + "/".join(f"{summ[k]:.3f}" for k in summ if k.startswith("P_ref_")), flush=True)
    for lg in a.leg:
        name, dirs, Vf, shf = lg.split(":")
        Ts, bs, ms, oo = [], [], [], []
        for d in dirs.split(","):
            T, p, Y, V, dt = read_dir(d, sp, Vf)
            rho = density(gas, idx, T, p, Y)
            Z, Tq, cc, dh = grid.coordinates(T, Y, species=sp)
            b, _ = grid.bin_index(Z, Tq, cc, dh)
            ood = np.zeros(len(T), bool)
            act = np.where(T >= 450.0)[0]
            ood[act] = model_step(T[act], Y[act], dt)[1]
            bs.append(b); ms.append(rho * V); oo.append(ood); Ts.append(reacting_mask(Tq, cc))
        cells = {"bin": np.concatenate(bs), "mass": np.concatenate(ms), "ood": np.concatenate(oo), "reacting": np.concatenate(Ts)}
        s = np.load(shf, allow_pickle=True)
        Zs, Tqs, ccs, dhs = grid.coordinates(s["T"], np.maximum(s["Y"], 0), species=[str(x) for x in s["species"]])
        bsh, _ = grid.bin_index(Zs, Tqs, ccs, dhs)
        summ, _ = coverage(cells, {"bin": bsh, "pass": s["pass"].astype(bool)}, None)
        summ.update({"shadow_checks": int(len(bsh)), "shadow_fail": float(1 - s["pass"].mean()), "snapshots": len(bs)})
        res["legs"][name] = summ
        print(f"[{a.label}] leg {name}: C {summ['C']:.4f} C_data {summ['C_data']:.4f} (shadow fail {100 * summ['shadow_fail']:.1f} % "
              f"of {len(bsh)}; OOD mass {summ['mass_ood']:.3f}, shadow-hole mass {summ['mass_shadow_fail']:.3f}, "
              f"unverified {summ['mass_unverified']:.3f}; {len(np.unique(cells['bin'][cells['reacting']]))} bins)", flush=True)
    if a.out:
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
