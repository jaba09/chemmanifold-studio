#!/usr/bin/env python3
"""E1 stage 3 (a): one-step band bias of the projection modes (e0/s2_bands.py logic, Case B only).
For each model and projection mode (abundance = default, uniform, clip; e0/libe0_v3.so) the plug-in one-step map
is applied to (i) the Case B ARC22 reference fields (caseB_smoke50 at 48, 49, 50 ms) and (ii) the model's own
coupled field 1 ms after the start (0.051 s). For (i) the ARC22 one-step map is reused from E0
(/home/ubuntu/runs/e0/cells/arc_B_ref_*.npz), so the ARC22 side is identical to E0 band_bias.csv. For (ii) the
species fields of the own 0.051 s saves no longer exist on disk (only T and Qdot are left in the legs), so the
E0 step-3 sample is used instead: 2000 cells per model stratified by T band, mass weights w (s3_<model>_B_0.051.npz:
Y0, T, dt, w), p from the reference field at the same cell; ARC22 one step recomputed (core.arc_onestep, as E0).
Band sums are then w-weighted (estimates of the full-field sums). Cells where ARC22 or the model failed are skipped.
Also the one-step element drift of the model step: per element (C H O N), net and mass-weighted absolute relative
change of the element mass over the step, per ms:
  net_e = sum_cells rho V (A(Y'-Y))_e / sum_cells rho V (A Y)_e / dt * 1e-3,   abs_e the same with |.| per cell.
Writes results/e1/projection_bands.csv (one row per model, mode, field set, band incl. 'all').
  E0_LIB=libe0_v3.so python e1/proj_bands.py"""
import os, sys
os.environ.setdefault("E0_LIB", "libe0_v3.so")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "e0"))
import numpy as np
import pandas as pd
import core
from legs import R
from fieldsets import BANDS, load_state, reference_sets, own_sets, mesh, A22
from s2_bands import sources, band_rows, SPEC

E0C = "/home/ubuntu/runs/e0/cells"
MODELS = ["iter4b/ens_s0123", "iter5b/ens_noxb_s0123"] + [f"iter4b/seed_s{i}" for i in range(4)] + ["iter4/elem_s0"]
MODES = {"abundance": 0, "uniform": 1, "clip": 2}


def drift(s, Yo, V, m):
    w = (s["rho"] * V)[m][:, None]
    e0 = s["Y"][m] @ A22.T; d = (Yo[m] - s["Y"][m]) @ A22.T
    tot = (w * e0).sum(0)
    return ((w * d).sum(0) / tot / s["dt"] * 1e-3, (w * np.abs(d)).sum(0) / tot / s["dt"] * 1e-3)


def own_s3(model, V):
    from fieldsets import band_of, BAND_NAMES, HF, W, RU
    c = np.load(f"{E0C}/s3_{model.replace('/', '__')}_B_0.051.npz")
    ref = load_state(*[x for x in reference_sets() if x[2] == "ref_0.05"][0][3:])
    idx = c["idx"]; n = len(idx)
    Y = np.maximum(c["Y0"].astype(float), 0.0); T = c["T"].astype(float); dt = c["dt"].astype(float)
    p = ref["p"][idx].astype(float); w = c["w"].astype(float)
    Ya = np.full((n, 22), np.nan); rca = np.zeros(n, int)
    for i in range(n):
        try:
            r, y, _, _ = core.arc_onestep(p[i], dt[i], Y[i], T[i])
        except Exception:
            r, y = -99, None
        rca[i] = r if (r != 0 or np.all(np.isfinite(y))) else 2
        if rca[i] == 0:
            Ya[i] = y
    okA = rca == 0
    from s2_bands import KS
    rows = []
    s = {"T": T, "Y": Y, "dt": dt[0]}
    for mode, code in MODES.items():
        sur = core.Surrogate(f"{R}/{model}/chemmanifold_model.txt", projection=code)
        Ym, To, rcm, ns = sur.advance(T, p, dt, Y)
        ok = okA & (rcm == 0)
        Rm = (w / dt)[:, None] * (Ym - Y); Ra = (w / dt)[:, None] * (np.where(okA[:, None], Ya, Y) - Y)
        Qm = -(Rm * HF).sum(1); Qa = -(Ra * HF).sum(1)
        e0 = Y[ok] @ A22.T; d = (Ym[ok] - Y[ok]) @ A22.T
        tot = (w[ok, None] * e0).sum(0)
        net = (w[ok, None] * d / dt[ok, None]).sum(0) / tot * 1e-3
        ab = (w[ok, None] * np.abs(d) / dt[ok, None]).sum(0) / tot * 1e-3
        base = {"model": model, "projection": mode, "case": "B", "field_set": "own", "source": "s3_sample_0.051",
                "time": 0.051, "dt": float(dt[0]), "model_fail": int((rcm != 0).sum()), "arc_fail": int((~okA).sum()),
                **{f"elem_net_{e}_per_ms": float(v) for e, v in zip("CHON", net)},
                **{f"elem_abs_{e}_per_ms": float(v) for e, v in zip("CHON", ab)}}
        # band_rows needs mass = rho V: pass w as rho*V by a stand-in state with rho = w, V = 1
        st = {"T": T, "rho": w}
        rows += band_rows(base, st, np.ones(n), Qm, Rm[:, KS], Qa, Ra[:, KS], ok)
        r = rows[-1]
        print(f"{model:22s} {mode:9s} own_s3_0.051 beta_HRR {r['beta_HRR']:+.4f}  elem_abs/ms "
              f"{' '.join('%.2e' % v for v in ab)}  (arc fail {base['arc_fail']}, model fail {base['model_fail']})",
              flush=True)
    return rows


def main():
    V = mesh("B")[2]
    sets = []
    for case, fs, lab, d, t in reference_sets():
        if case == "B":
            sets.append(("ref", lab, d, t, None))
    own = {m: (d, t, leg) for m, mf, case, leg, d, t, rel in own_sets() if case == "B" and rel == 1.0}
    rows = []
    for model in MODELS:
        rows += own_s3(model, V)
    for lab_set in sets + [("own", m, *own[m]) for m in MODELS if m in own]:
        fs = lab_set[0]
        if fs == "ref":
            _, lab, d, t, _ = lab_set
            s = load_state(d, t)
            a = np.load(f"{E0C}/arc_B_{lab}.npz")
            okA = a["rc"] == 0
            Qa, Ra = sources(s, np.where(okA[:, None], a["Yo"].astype(float), s["Y"]), V)
            mlist = MODELS
        else:
            _, model, d, t, leg = lab_set
            s = load_state(d, t)
            a = np.load(f"{E0C}/s2_{model.replace('/', '__')}_B_own_{t}.npz")
            n = len(s["T"]); okA = np.zeros(n, bool); okA[a["idx"]] = a["ok"]
            Qa = np.zeros(n); Qa[a["idx"]] = a["Qa"]; Ra = np.zeros((n, len(SPEC))); Ra[a["idx"]] = a["Ra"]
            lab = f"own_{t}"; mlist = [model]
        for model in mlist:
            for mode, code in MODES.items():
                sur = core.Surrogate(f"{R}/{model}/chemmanifold_model.txt", projection=code)
                Ym, To, rcm, ns = sur.advance(s["T"], s["p"], s["dt"], s["Y"])
                ok = okA & (rcm == 0) & (s["T"] >= BANDS[0])
                Qm, Rm = sources(s, Ym, V)
                net, ab = drift(s, Ym, V, ok)
                base = {"model": model, "projection": mode, "case": "B", "field_set": fs, "source": lab,
                        "time": float(t), "dt": s["dt"], "model_fail": int((rcm[s["T"] >= BANDS[0]] != 0).sum()),
                        **{f"elem_net_{e}_per_ms": float(v) for e, v in zip("CHON", net)},
                        **{f"elem_abs_{e}_per_ms": float(v) for e, v in zip("CHON", ab)}}
                rows += band_rows(base, s, V, Qm, Rm, Qa, Ra, ok)
                r = rows[-1]
                print(f"{model:22s} {mode:9s} {lab:12s} beta_HRR {r['beta_HRR']:+.4f}  elem_abs/ms "
                      f"{' '.join('%.2e' % v for v in ab)}", flush=True)
    out = os.path.join(HERE, "..", "results", "e1"); os.makedirs(out, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "projection_bands.csv"), index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
