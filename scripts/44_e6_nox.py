#!/usr/bin/env python3
"""E6 (docs/experiments/LOG.md section "E6"): separate NOx model on top of the E2 4-member ensemble.

  python scripts/44_e6_nox.py parity BASE_ENS NOX_ENS PAIRS.npz OUT_DIR [--ref-src DIR] [--n 2000]
      C core cme_nox_apply (fluent/udf/chemmanifold_ensemble.c) vs a numpy twin (chemmanifold.moe.CPUFastMoE) on
      n physics pairs, and, with --ref-src (an unmodified copy of fluent/udf), cme_advance of the new core vs the
      old one (must be bit-identical: the override is off unless asked for).
  python scripts/44_e6_nox.py score [RESULTS_DIR=results/e6]
      reads /home/ubuntu/runs/e6 (legs: anal/ and *_full/; budget/*.json from scripts/34_no_budget.py, written by
      openfoam/e6/run_e6.sh: the legs' own fields and the one-step NO on the ARC22 reference fields, Case B 50 ms and
      Case A 0.31 s) and scores E6-a..E6-d against the pre-registered thresholds (LOG section "E6"):
      e6_metrics.json/.csv and e6_verdicts.csv. Hot = T > 1500 K. E6-b "front shift change" = | max shift(E6) -
      max shift(BASE) | (shift = max over x = 0, 1, 1.8 mm of |front - ARC22 front|, tools/leg_gate.py); the direct
      front difference max |front_E6 - front_BASE| is reported too.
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


# ----------------------------------------------------------------------------------------------- scoring
RUNS = "/home/ubuntu/runs/e6"
COV = "/home/ubuntu/runs/covloop"
FRONT_REF = np.array([3.975, 2.675, 1.225]); HREF = 4540.0       # tools/leg_gate.py (Case B ARC22 reference)
OUT_NO_REF = 6.7710903325e-05   # ARC22 reference (caseB_smoke50) flow-weighted outlet NO at 50 ms, outletNOxMean


def rd(p):
    import re
    s = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    return np.array(s[m.end():].split(None, int(m.group(1)))[:int(m.group(1))], float)


def caseB_front_hrr(leg, t):
    """front y(T = 1500 K) at x = 0, 1, 1.8 mm [mm] and HRR / ARC22 (tools/leg_gate.py definitions)."""
    x, y = rd(f"{COV}/caseB_anal/0.001/Cx"), rd(f"{COV}/caseB_anal/0.001/Cy")
    xs = np.unique(np.round(x, 10)); V = rd(f"{COV}/caseB_moe_hrr/anal/0.052/V")
    T, Q = rd(f"{leg}/anal/{t}/T"), rd(f"{leg}/anal/{t}/Qdot")
    f = []
    for xc in (0, 1e-3, 1.8e-3):
        sel = np.isclose(x, xs[np.argmin(abs(xs - xc))]); o = np.argsort(y[sel])
        f.append(y[sel][o][np.argmax(T[sel][o] > 1500)] * 1e3)
    f = np.array(f)
    return f, float(np.abs(f - FRONT_REF).max()), float((Q * V).sum() / 50e-6 / HREF)


def caseA_hot_dT(full, t):
    """V-weighted mean |T - T_ARC22 control| over cells hot (> 1500 K) in either field (scoreA.py)."""
    V = rd(f"{COV}/caseA_diag/0.3075/V"); c = rd(f"{COV}/caseA_arc22_ctrl_fix_ascii/{t}/T"); f = rd(f"{full}/{t}/T")
    e = (f > 1500) | (c > 1500)
    return float((np.abs(f - c)[e] * V[e]).sum() / V[e].sum())


def bj(name):
    p = f"{RUNS}/budget/{name}.json"
    return json.load(open(p)) if os.path.exists(p) else None


def hot_ratio(d, t):
    return d[t]["S_NO_moe_hot"] / d[t]["S_NO_arc_hot"]


def cmd_score(a):
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    X, MP, ID = a.label, {"e6": "n", "e6b": "b"}[a.label], a.label.upper().replace("E6B", "E6b")
    M, rows = {}, []
    legs = f"{RUNS}/legs"
    # Case B legs: front / HRR at 2 and 10 ms; NO budget and outlet NO at 10 ms
    for lab in ("base", X):
        leg = f"{legs}/caseB_{lab}_10ms"
        for t, tl in (("0.052", "2ms"), ("0.06", "10ms")):
            if os.path.exists(f"{leg}/anal/{t}/T"):
                f, sh, h = caseB_front_hrr(leg, t)
                M[f"B_{lab}_{tl}_front_mm"] = f.round(3).tolist(); M[f"B_{lab}_{tl}_maxshift_mm"] = sh; M[f"B_{lab}_{tl}_hrr"] = h
        d = bj(f"caseB_{lab}_10ms")
        if d and "0.06" in d:
            M[f"B_{lab}_10ms_NOsrc_hot_ratio"] = hot_ratio(d, "0.06")
            M[f"B_{lab}_10ms_NOsrc_ratio"] = d["0.06"]["S_NO_moe"] / d["0.06"]["S_NO_arc"]
            r = d["0.06"]
            if r.get("outlet_mass_flow_kg_s_per_m"):
                M[f"B_{lab}_10ms_outletNO"] = r["F_NO_out"] / r["outlet_mass_flow_kg_s_per_m"]
                M[f"B_{lab}_10ms_outletNO_rel"] = M[f"B_{lab}_10ms_outletNO"] / OUT_NO_REF - 1.0
    # Case A legs
    for lab in ("base", X):
        full = f"{legs}/caseA25_{lab}_full"
        if os.path.exists(f"{full}/0.325/T"):
            M[f"A_{lab}_25ms_hot_dT_K"] = caseA_hot_dT(full, "0.325")
        d = bj(f"caseA25_{lab}")
        if d and "0.31" in d:
            M[f"A_{lab}_leg_NOsrc_hot_ratio_0.31"] = hot_ratio(d, "0.31")
    # one-step on ARC22 reference fields
    for c, t in (("B", "0.05"), ("A", "0.31")):
        for lab in ("base", X) + tuple(f"{MP}{i}" for i in range(4)):
            d = bj(f"ref_{c}_{lab}")
            if d and t in d:
                M[f"ref{c}_{lab}_NOsrc_hot_ratio"] = hot_ratio(d, t)
                M[f"ref{c}_{lab}_NO_relerr_hot_median"] = d[t]["NO_relerr_hot_median"]
        mem = [M.get(f"ref{c}_{MP}{i}_NOsrc_hot_ratio") for i in range(4)]
        if all(v is not None for v in mem):
            M[f"ref{c}_member_ratio_sd"] = float(np.std(mem, ddof=1))

    def g(k):
        return M.get(k)

    def verdict(sup, ref):
        if ref:   # a refutation is final even while other inputs are pending
            return "refuted"
        return "pending" if sup is None else ("supported" if sup else "not supported")

    # E6-a
    e, b, o = g(f"B_{X}_10ms_NOsrc_hot_ratio"), g("B_base_10ms_NOsrc_hot_ratio"), g(f"B_{X}_10ms_outletNO_rel")
    sup = None if None in (e, b, o) else (0.8 <= e <= 1.25 and abs(o) <= 0.20 and b < 0.6)
    rows.append((f"{ID}-a", verdict(sup, e is not None and not (0.5 <= e <= 2.0)),
                 f"E6 hot NO source {e and round(e, 3)}x, outlet NO {o and round(100 * o, 1)} %, BASE {b and round(b, 3)}x"))
    # E6-b
    ch = []
    for tl in ("2ms", "10ms"):
        s1, s0 = g(f"B_{X}_{tl}_maxshift_mm"), g(f"B_base_{tl}_maxshift_mm")
        h1, h0 = g(f"B_{X}_{tl}_hrr"), g(f"B_base_{tl}_hrr")
        if None not in (s1, s0, h1, h0):
            M[f"B_{tl}_dshift_mm"] = abs(s1 - s0); M[f"B_{tl}_dhrr_pp"] = abs(h1 - h0) * 100
            f1, f0 = np.array(g(f"B_{X}_{tl}_front_mm")), np.array(g(f"B_base_{tl}_front_mm"))
            M[f"B_{tl}_front_diff_max_mm"] = float(np.abs(f1 - f0).max())
            ch += [(M[f"B_{tl}_dshift_mm"], 0.1), (M[f"B_{tl}_dhrr_pp"], 2.0)]
    if None not in (g(f"A_{X}_25ms_hot_dT_K"), g("A_base_25ms_hot_dT_K")):
        M["A_25ms_d_hot_dT_K"] = abs(g(f"A_{X}_25ms_hot_dT_K") - g("A_base_25ms_hot_dT_K")); ch.append((M["A_25ms_d_hot_dT_K"], 5.0))
    sup = None if len(ch) < 5 else all(v < lim for v, lim in ch)
    rows.append((f"{ID}-b", verdict(sup, any(v > 2 * lim for v, lim in ch)),
                 "; ".join(f"{k} {round(M[k], 3)}" for k in ("B_2ms_dshift_mm", "B_2ms_dhrr_pp", "B_10ms_dshift_mm", "B_10ms_dhrr_pp", "A_25ms_d_hot_dT_K") if k in M)))
    # E6-c
    e, dt6, dt0 = g(f"refA_{X}_NOsrc_hot_ratio"), g(f"A_{X}_25ms_hot_dT_K"), g("A_base_25ms_hot_dT_K")
    sup = None if None in (e, dt6, dt0) else (0.5 <= e <= 2.0 and dt6 < 30.0)
    ref = (e is not None and not (0.25 <= e <= 4.0)) or (None not in (dt6, dt0) and dt6 >= 30.0 and dt0 < 30.0)
    rows.append((f"{ID}-c", verdict(sup, ref), f"Case A ref-field E6 hot NO source {e and round(e, 3)}x; hot |dT| 25 ms E6 {dt6 and round(dt6, 1)} K, BASE {dt0 and round(dt0, 1)} K"))
    # E6-d
    eB, eA, sB, sA = g(f"refB_{X}_NO_relerr_hot_median"), g(f"refA_{X}_NO_relerr_hot_median"), g("refB_member_ratio_sd"), g("refA_member_ratio_sd")
    sup = None if None in (eB, eA, sB, sA) else (eB < 0.3 and eA < 0.3 and sB < 0.2 and sA < 0.2)
    rows.append((f"{ID}-d", verdict(sup, any(v is not None and v > 0.6 for v in (eB, eA))),
                 f"median rel error B {eB and round(eB, 3)}, A {eA and round(eA, 3)}; member ratio sd B {sB and round(sB, 3)}, A {sA and round(sA, 3)}"))
    json.dump(M, open(out / "e6_metrics.json", "w"), indent=1)
    with open(out / "e6_metrics.csv", "w") as f:
        f.write("metric,value\n")
        for k, v in M.items():
            f.write(f"{k},{json.dumps(v) if isinstance(v, list) else v}\n")
    with open(out / "e6_verdicts.csv", "w") as f:
        f.write("id,verdict,numbers\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    for r in rows:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")
    return 0


def cmd_gate(a):
    """E6b offline gate: held-out hot pairs (T > 1500 K of general/pairs.npz, never drawn in training), n drawn with
    seed 44; NOx ensemble (mean rate) sum NO increment / ARC22 in 0.8-1.25 and median relative NO error < 0.3."""
    from chemmanifold.moe import CPUFastMoE
    d = np.load(a.pairs, allow_pickle=True)
    sp = [str(x) for x in d["species"]]; k = sp.index("NO")
    hot = np.where(d["T"] > 1500)[0]
    i = np.sort(np.random.default_rng(44).choice(hot, min(a.n, len(hot)), replace=False))
    T, Y, dt, ref = d["T"][i], d["Y"][i], d["dt"][i], d["dY"][i, k]
    res = {"pairs": a.pairs, "n": int(len(i)), "members": a.members.split(",")}
    preds = []
    for m in a.members.split(","):
        R = CPUFastMoE.load(os.path.join(m, "moe.npz")).rate(T, Y, dt)[0][:, k] * dt
        preds.append(R)
    nz = ref != 0
    def stats(p):
        return {"sum_ratio": float(p.sum() / ref.sum()), "median_relerr": float(np.median(np.abs(p[nz] - ref[nz]) / np.abs(ref[nz])))}
    res["members_stats"] = [stats(p) for p in preds]
    res.update(stats(np.mean(preds, 0)))
    res["pass"] = bool(0.8 <= res["sum_ratio"] <= 1.25 and res["median_relerr"] < 0.3)
    print(json.dumps(res, indent=1))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(a.out, "w"), indent=1)
    return 0 if res["pass"] else 1


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("parity")
    p.add_argument("base"); p.add_argument("nox"); p.add_argument("pairs"); p.add_argument("out")
    p.add_argument("--ref-src"); p.add_argument("--n", type=int, default=2000)
    p = sub.add_parser("score")
    p.add_argument("out", nargs="?")
    p.add_argument("--label", default="e6", choices=["e6", "e6b"])
    p = sub.add_parser("gate")
    p.add_argument("members", help="comma-separated NOx model dirs (mean rate = the plug-in's blend mean)")
    p.add_argument("out")
    p.add_argument("--pairs", default="/home/ubuntu/runs/covloop/general/pairs.npz")
    p.add_argument("--n", type=int, default=50000)
    a = ap.parse_args()
    if a.cmd == "score" and not a.out:
        a.out = str(ROOT / "results" / a.label)
    sys.exit({"parity": cmd_parity, "score": cmd_score, "gate": cmd_gate}[a.cmd](a))


if __name__ == "__main__":
    main()
