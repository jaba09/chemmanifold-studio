#!/usr/bin/env python3
"""E6 (docs/experiments/LOG.md section "E6"): separate NOx model on top of the E2 4-member ensemble.

  python scripts/44_e6_nox.py parity BASE_ENS NOX_ENS PAIRS.npz OUT_DIR [--ref-src DIR] [--n 2000]
      C core cme_nox_apply (fluent/udf/chemmanifold_ensemble.c) vs a numpy twin (chemmanifold.moe.CPUFastMoE) on
      n physics pairs, and, with --ref-src (an unmodified copy of fluent/udf), cme_advance of the new core vs the
      old one (must be bit-identical: the override is off unless asked for).
  python scripts/44_e6_nox.py onestep BASE_ENS NOX_ENS NOX_MEMBER_DIRS... --fields CASE:TIME[:label] ... OUT_DIR
      one-step NO on ARC22 reference fields (E6-c, E6-d).
  python scripts/44_e6_nox.py score RESULTS_DIR
      reads the leg / budget / one-step outputs and scores E6-a..E6-d against the pre-registered thresholds.
"""
import argparse, ctypes, json, os, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import numpy as np

dp = ctypes.POINTER(ctypes.c_double)
P0 = 101325.0


class CmOptions(ctypes.Structure):
    _fields_ = [("T_freeze", ctypes.c_double), ("max_substeps", ctypes.c_int), ("ood_action", ctypes.c_int),
                ("T_margin", ctypes.c_double), ("y_margin", ctypes.c_double), ("p_tol", ctypes.c_double),
                ("check_ood", ctypes.c_int)]


class CmInfo(ctypes.Structure):
    _fields_ = [("flags", ctypes.c_uint), ("n_sub", ctypes.c_int), ("dt_sub", ctypes.c_double),
                ("Z", ctypes.c_double), ("manifold_ratio", ctypes.c_double), ("data_ratio", ctypes.c_double),
                ("hrr", ctypes.c_double), ("T_out", ctypes.c_double)]


def core_lib(src_dir, so, nox=True):
    srcs = [str(Path(src_dir) / f) for f in ("chemmanifold_core.c", "chemmanifold_ensemble.c")]
    subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", str(so)] + srcs + ["-lm"], check=True)
    lib = ctypes.CDLL(str(so))
    lib.cme_load.restype = ctypes.c_void_p
    lib.cme_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    lib.cme_member.restype = ctypes.c_void_p
    lib.cme_member.argtypes = [ctypes.c_void_p, ctypes.c_int]
    lib.cme_n_members.argtypes = [ctypes.c_void_p]
    lib.cme_species_name.restype = ctypes.c_char_p
    lib.cme_species_name.argtypes = [ctypes.c_void_p, ctypes.c_int]
    lib.cm_default_options.argtypes = [ctypes.POINTER(CmOptions)]
    lib.cme_advance.argtypes = [ctypes.c_void_p, ctypes.POINTER(CmOptions), dp, ctypes.c_double, ctypes.c_double,
                                ctypes.c_double, ctypes.POINTER(CmInfo), dp]
    lib.cm_enthalpy.restype = ctypes.c_double
    lib.cm_enthalpy.argtypes = [ctypes.c_void_p, dp, ctypes.c_double]
    lib.cm_temperature.restype = ctypes.c_double
    lib.cm_temperature.argtypes = [ctypes.c_void_p, dp, ctypes.c_double, ctypes.c_double]
    if nox:
        lib.cme_nox_apply.argtypes = [ctypes.c_void_p, ctypes.POINTER(CmOptions), dp, ctypes.c_double,
                                      ctypes.c_double, ctypes.c_double, dp, ctypes.c_double, dp, dp]
        lib.cme_nox_is_override.argtypes = [ctypes.c_void_p, ctypes.c_int]
        lib.cm_rate.argtypes = [ctypes.c_void_p, dp, ctypes.c_double, ctypes.c_double, dp]
    return lib


def load_ens(lib, path):
    err = ctypes.create_string_buffer(512)
    e = lib.cme_load(str(path).encode(), err, 512)
    if not e:
        sys.exit(f"cannot load {path}: {err.value.decode()}")
    return e


def options(lib):
    o = CmOptions()
    lib.cm_default_options(ctypes.byref(o))
    o.T_freeze, o.max_substeps, o.ood_action, o.check_ood = 600.0, 50, 0, 1   # userChemStep defaults
    return o


def ptr(a):
    return a.ctypes.data_as(dp)


def model_arrays(path):
    """species, element names and A (Ne x Ns) of a chemmanifold_model.txt."""
    sp = el = A = None
    with open(path) as f:
        for line in f:
            t = line.split()
            if t[:2] == ["S", "species"]:
                sp = t[3:]
            elif t[:2] == ["S", "elements"]:
                el = t[3:]
            elif t[:2] == ["A", "A"]:
                A = np.array(t[3:], float)
            if sp and el and A is not None:
                break
    return sp, el, A.reshape(len(el), len(sp))


def ens_members(path):
    return [l.split()[1] for l in open(path) if l.startswith("member ")]


def base_step(lib, ens, o, Y0, T0, dt):
    """cme_advance per state: Y_base, T_base, flags, hrr."""
    n, S = Y0.shape
    Yb, Tb, fl, hrr = Y0.copy(), np.array(T0, float), np.zeros(n, np.uint32), np.zeros(n)
    info = CmInfo()
    for i in range(n):
        y = np.ascontiguousarray(Yb[i])
        lib.cme_advance(ens, ctypes.byref(o), ptr(y), T0[i], P0, dt[i], ctypes.byref(info), None)
        Yb[i], Tb[i], fl[i], hrr[i] = y, info.T_out, info.flags, info.hrr
    return Yb, Tb, fl, hrr


def nox_step(lib, nox, o, Y0, T0, dt, Yb, Tb, hrr=None):
    n = len(T0)
    Y, To, rc = Yb.copy(), np.array(Tb, float), np.zeros(n, int)
    hh = np.zeros(n) if hrr is None else hrr.copy()
    for i in range(n):
        y = np.ascontiguousarray(Y[i]); t = ctypes.c_double(0.0); h = ctypes.c_double(hh[i])
        rc[i] = lib.cme_nox_apply(nox, ctypes.byref(o), ptr(np.ascontiguousarray(Y0[i])), T0[i], P0, dt[i], ptr(y),
                                  Tb[i], ctypes.byref(t), ctypes.byref(h))
        Y[i], To[i], hh[i] = y, t.value, h.value
    return Y, To, rc, hh


def cmd_parity(a):
    from chemmanifold.moe import CPUFastMoE, nox_override
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    lib = core_lib(ROOT / "fluent" / "udf", out / "libcore_e6.so")
    base, nox = load_ens(lib, a.base), load_ens(lib, a.nox)
    o = options(lib)
    mem = ens_members(a.nox)
    species, el, A = model_arrays(mem[0])
    members = [CPUFastMoE.load(str(Path(p).parent / "moe.npz")) for p in mem]
    d = np.load(a.pairs, allow_pickle=True)
    if [str(s) for s in d["species"]] != species:
        sys.exit("pairs species order differs from the model")
    rng = np.random.default_rng(44)
    T = d["T"]
    hot = np.where(T > 1500)[0]; mid = np.where((T > 600) & (T <= 1500))[0]; cold = np.where(T <= 600)[0]
    n = a.n
    idx = np.concatenate([rng.choice(hot, n // 2, replace=False), rng.choice(mid, n // 4, replace=False),
                          rng.choice(len(T), n - n // 2 - n // 4 - (n // 20), replace=False),
                          rng.choice(cold, n // 20, replace=False)])
    T0, Y0, dt = T[idx].astype(float), d["Y"][idx].astype(float), d["dt"][idx].astype(float).copy()
    dt[: n // 10] = 2e-7                       # below dt_min: one dt_min step, scaled
    dt[n // 10: n // 5] = 3.3e-3               # above dt_max: 4 sub-steps
    Yb, Tb, fl, hrr = base_step(lib, base, o, Y0, T0, dt)
    Yc, Tc, rc, _ = nox_step(lib, nox, o, Y0, T0, dt, Yb, Tb, hrr)
    Yn = nox_override(members, A, species, Y0, T0, dt, Yb, Tb, T_freeze=o.T_freeze)
    kN2 = species.index("N2"); rowN = int(np.argmax(A[:, kN2]))
    ovr = [k for k in range(len(species)) if lib.cme_nox_is_override(nox, k)]
    act = T0 >= 600
    dmax = np.abs(Yc - Yn).max()
    rel = np.abs(Yc[:, ovr] - Yn[:, ovr]) / (np.abs(Yn[:, ovr] - Y0[:, ovr]) + 1e-12)
    Nbal = np.abs((Yc - Y0) @ A[rowN])
    sumdev = np.abs(Yc[act].sum(1) - 1.0)   # frozen cells keep the base output as it is
    unch = np.array_equal(Yc[~act], Yb[~act])
    res = {"n": int(n), "n_active": int(act.sum()), "override_species": [species[k] for k in ovr],
           "max_abs_dY_C_vs_numpy": float(dmax), "max_rel_dN_C_vs_numpy": float(rel.max()),
           "median_rel_dN_C_vs_numpy": float(np.median(rel)),
           "max_N_imbalance": float(Nbal.max()), "max_sumY_dev": float(sumdev.max()),
           "frozen_cells_unchanged": bool(unch), "rc_counts": {str(k): int((rc == k).sum()) for k in np.unique(rc)},
           "T_change_max_K": float(np.abs(Tc - Tb)[act].max()), "T_change_median_K": float(np.median(np.abs(Tc - Tb)[act]))}
    res["pass"] = bool(dmax < 1e-12 and rel.max() < 1e-8 and Nbal.max() < 1e-12 and sumdev.max() < 1e-12 and unch)
    if a.ref_src:
        ref = core_lib(a.ref_src, out / "libcore_ref.so", nox=False)
        rb = load_ens(ref, a.base); ro = options(ref)
        Yr, Tr, flr, hr = base_step(ref, rb, ro, Y0, T0, dt)
        res["off_bit_identical"] = bool(np.array_equal(Yr, Yb) and np.array_equal(Tr, Tb) and np.array_equal(flr, fl)
                                        and np.array_equal(hr, hrr))
        res["pass"] = res["pass"] and res["off_bit_identical"]
    print(json.dumps(res, indent=1))
    json.dump(res, open(out / "parity.json", "w"), indent=1)
    return 0 if res["pass"] else 1


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("parity")
    p.add_argument("base"); p.add_argument("nox"); p.add_argument("pairs"); p.add_argument("out")
    p.add_argument("--ref-src"); p.add_argument("--n", type=int, default=2000)
    a = ap.parse_args()
    sys.exit({"parity": cmd_parity}[a.cmd](a))


if __name__ == "__main__":
    main()
