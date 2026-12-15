#!/usr/bin/env python3
"""ANNBENCH S7a offline (L0): hot NO-equivalent increment ratio with and without the NOx sub-model (LOG "ANNBENCH S7").

  python scripts/54_s7_noxsub_offline.py HELDOUT.npz --ens DIR,DIR,... --out OUT.json [--parity 300] [--threads 2]

On the test pairs with T > 1500 K, q = Y_NO + 30/46 Y_NO2 and the metric is sum(dq_pred) / sum(dq_ref), also per
T band (1500-1800, 1800-2100, > 2100 K), plus the median per-pair relative error |dq_pred - dq_ref| / |dq_ref|
(pairs with dq_ref != 0). Variants:
  base    the ensemble alone (mean member rate, element projection, as scripts/52 Ensemble.step)
  noxsub  the ensemble step followed by noxsub (chemmanifold/noxsub.py, C kernel arc_noxsub.c)
  upper   noxsub fed with the reference end state (Y0 + dY, T from its enthalpy): upper bound of the freezing
--parity N first checks C against the numpy twin on N states (max relative |dY_NO| difference) and times the C call.
"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import torch
from chemmanifold import annbench as ab
from chemmanifold import noxsub as nsm
from chemmanifold.moe import RolloutThermo, project_elements
from chemmanifold.general_sampling import SKEL

F = 30.006 / 46.005
BANDS = [(1500, 1800), (1800, 2100), (2100, 1e9)]


def metrics(dq, dqr, T):
    out = {"ratio": float(dq.sum() / dqr.sum()), "n": int(len(dq))}
    nz = dqr != 0
    out["med_rel_err"] = float(np.median(np.abs(dq[nz] - dqr[nz]) / np.abs(dqr[nz])))
    for lo, hi in BANDS:
        b = (T >= lo) & (T < hi)
        out[f"ratio_{lo}_{int(min(hi, 9999))}"] = float(dq[b].sum() / dqr[b].sum()) if b.any() else None
        out[f"n_{lo}_{int(min(hi, 9999))}"] = int(b.sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("heldout")
    ap.add_argument("--ens", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--parity", type=int, default=300)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tmin", type=float, default=1500.0)
    ap.add_argument("--lib", default=os.path.join(os.environ.get("TMPDIR", "/tmp"), "libarc_noxsub.so"))
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    H = dict(np.load(a.heldout, allow_pickle=True))
    sp = [str(s) for s in H["species"]]
    hot = H["T"] > a.tmin
    T0, Y0, dt, dY = H["T"][hot], H["Y"][hot], H["dt"][hot], H["dY"][hot]
    iNO, iNO2 = sp.index("NO"), sp.index("NO2")
    th = RolloutThermo(sp, SKEL)
    A = th.proj.A.numpy()
    C = nsm.CNoxSub(nsm.build_c(a.lib))
    res = {"heldout": a.heldout, "ens": a.ens, "tmin": a.tmin}
    if a.parity:
        Pn = nsm.NoxSub()
        idx = np.random.default_rng(0).choice(len(T0), min(a.parity, len(T0)), replace=False)
        mx = 0.0
        for i in idx:
            y1 = Y0[i] + dY[i]
            p_, _, _ = Pn.apply(Y0[i], T0[i], y1, T0[i], dt[i])
            c_, _, _ = C.apply(Y0[i], T0[i], y1, T0[i], dt[i])
            mx = max(mx, abs(p_[iNO] - c_[iNO]) / max(abs(p_[iNO] - Y0[i][iNO]), 1e-300))
        res["parity_max_rel_dNO"] = float(mx)
        print(f"parity C vs numpy on {len(idx)} states: max rel |dY_NO| diff {mx:.3e}", flush=True)
    # reference end state and T
    tY0, tT0 = torch.as_tensor(Y0), torch.as_tensor(T0)
    h0 = th.nasa.enthalpy(tY0, tT0)
    Yr = Y0 + dY
    Tr = th.nasa(torch.as_tensor(Yr), h0, tT0).numpy()
    # ensemble step (mean member rate, element projection)
    ms = [ab.load_any(d) for d in a.ens.split(",")]
    t = time.time()
    R = np.mean([m.rate(T0, Y0, dt) for m in ms], 0)
    t_ens = time.time() - t
    Yb = project_elements(Y0, Y0 + dt[:, None] * R, A)
    Tb = th.nasa(torch.as_tensor(Yb), h0, tT0).numpy()
    q = lambda Y: Y[:, iNO] + F * Y[:, iNO2]
    dqr = q(Yr) - q(Y0)
    res["base"] = metrics(q(Yb) - q(Y0), dqr, T0)
    print("base", json.dumps(res["base"]), flush=True)
    for name, Y1, T1 in (("noxsub", Yb, Tb), ("upper", Yr, Tr)):
        Yn = np.empty_like(Y1)
        nsub = np.zeros(len(T0), int)
        nrc = 0
        t = time.time()
        for i in range(len(T0)):
            Yn[i], nsub[i], rc = C.apply(Y0[i], T0[i], Y1[i], T1[i], dt[i])
            nrc += rc != 0
        el = time.time() - t
        res[name] = metrics(q(Yn) - q(Y0), dqr, T0)
        res[name].update({"substeps_median": float(np.median(nsub)), "substeps_p99": float(np.quantile(nsub, 0.99)),
                          "frac_nmax": float((nsub >= nsm.NMAX).mean()), "newton_not_converged": int(nrc),
                          "us_per_state_ctypes": 1e6 * el / len(T0)})
        print(name, json.dumps(res[name]), flush=True)
    res["ens_us_per_state_batch"] = 1e6 * t_ens / len(T0)
    json.dump(res, open(a.out, "w"), indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
