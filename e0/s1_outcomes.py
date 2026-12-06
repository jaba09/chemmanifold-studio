#!/usr/bin/env python3
"""E0 step 1: outcome table of every COVLOOP coupled leg, from its saved fields and monitors (read-only).

Case B (slit burner, legs start from the ARC22 caseB_smoke50 flame at 50 ms): at 0.5, 1, 2 and 10 ms after the start
(where saved): front position y(T = 1500 K) on the axis (x = 0) and off-axis (x = 1.0 and 1.8 mm), as tools/leg_gate.py,
shift vs the ARC22 flame; HRR = sum(Qdot V) ratio to ARC22; Tmax change; outlet NO (phi-weighted, outletNOxMean
monitor) ratio; hot-zone NO (volume-weighted mean over T > 1500 K) ratio; flame lost (no T > 1500 K on the axis line, or
HRR ratio < 0.1). The ARC22 comparator is the steady flame at 50 ms (as the gate: fixed reference front and HRR).
Case A (lab flame, 5 deg wedge, legs start from the ARC22 flame_ext at 0.3 s): at every save, vs the ARC22 control leg
at the same time (caseA_moe_* vs caseA_arc22_ctrl, caseA25_moe_* vs caseA_arc22_ctrl_fix, the FIXWALL control):
flame base shift (lowest axial x with T > 1500 K), hot volume (T > 1500 K) change, HRR ratio, Tmax change, hot-zone NO
ratio (volume-weighted mean over T > 1500 K, as tools/scoreA.py), exhaust NO ratio (outletNOx_wall-fff-fluid-exhaust
monitor), the first monitor time with min T < 295 K (cold pocket anywhere; the start field has min T 300 K), the
volume inside the control's flame (control T > 1500 K) where the leg is below 1000 K, and the first save where that
volume exceeds 1 % of the control's hot volume (cold pocket in the flame).
  python e0/s1_outcomes.py --out /home/ubuntu/runs/e0/outcomes.csv
"""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import foam
from legs import R, legs, CASEB_REF, CASEA_CTRL

XB = (0.0, 1e-3, 1.8e-3)
WEDGE = 360.0 / 5.0


def monitor(case, name, col_name):
    """last value per time of a postProcessing .dat column (restarts: later files override)."""
    files = sorted(glob.glob(f"{case}/postProcessing/{name}/*/*.dat"), key=lambda f: float(f.split("/")[-2]))
    rows = {}
    for f in files:
        hdr = None
        for line in open(f):
            if line.startswith("#"):
                if "Time" in line:
                    hdr = re.split(r"\t+|\s{2,}", line[1:].strip())
                continue
            v = line.split()
            if hdr is None or len(v) < 2:
                continue
            try:
                rows[float(v[0])] = v
            except ValueError:
                pass
        col = hdr
    if not rows:
        return None
    return rows, col


def mon_value(case, name, field, t):
    r = monitor(case, name, field)
    if r is None:
        return np.nan
    rows, hdr = r
    hdr = [h.strip() for h in hdr]
    if field not in hdr:
        return np.nan
    j = hdr.index(field)
    ts = np.array(sorted(rows))
    k = np.argmin(abs(ts - t))
    if abs(ts[k] - t) > 2e-4:
        return np.nan
    try:
        return float(rows[ts[k]][j])
    except (ValueError, IndexError):
        return np.nan


def cold_pocket(case, thr=295.0):
    files = sorted(glob.glob(f"{case}/postProcessing/minMaxT/*/*.dat"), key=lambda f: float(f.split("/")[-2]))
    tmin = {}
    for f in files:
        for line in open(f):
            if line.startswith("#"):
                continue
            v = line.split("\t")
            v = [x.strip() for x in v if x.strip()]
            if len(v) > 2 and v[1] == "T":
                tmin[float(v[0])] = float(v[2])
    if not tmin:
        return np.nan, np.nan
    ts = np.array(sorted(tmin)); vals = np.array([tmin[t] for t in ts])
    cold = np.where(vals < thr)[0]
    return (ts[cold[0]] if len(cold) else np.nan), vals.min()


def caseB_mesh():
    x = foam.read_scalar(f"{R}/caseB_anal/0.001/Cx")
    y = foam.read_scalar(f"{R}/caseB_anal/0.001/Cy")
    V = foam.read_scalar(f"{R}/caseB_moe_hrr/anal/0.052/V")
    return x, y, V


def front(T, x, y):
    xs = np.unique(np.round(x, 10))
    out = []
    for xc in XB:
        sel = np.isclose(x, xs[np.argmin(abs(xs - xc))])
        o = np.argsort(y[sel])
        hot = T[sel][o] > 1500
        out.append(y[sel][o][np.argmax(hot)] * 1e3 if hot.any() else np.nan)
    return np.array(out)


def metricsB(c, t, x, y, V):
    T, Q, NO = c.field(t, "T"), c.field(t, "Qdot"), c.field(t, "NO")
    hot = T > 1500
    return {"front": front(T, x, y), "HRR": (Q * V).sum(), "Tmax": T.max(),
            "NO_hot": (NO[hot] * V[hot]).sum() / V[hot].sum() if hot.any() else np.nan,
            "NO_out": mon_value(c.case, "outletNOxMean", "weightedAverage(NO)", float(t))}


def metricsA(c, t, x, V):
    T, Q, NO = c.field(t, "T"), c.field(t, "Qdot"), c.field(t, "NO")
    hot = T > 1500
    return {"T": T, "base": x[hot].min() * 1e3 if hot.any() else np.nan, "Vhot": V[hot].sum() * WEDGE * 1e6,
            "HRR": (Q * V).sum() * WEDGE, "Tmax": T.max(),
            "NO_hot": (NO[hot] * V[hot]).sum() / V[hot].sum() if hot.any() else np.nan,
            "NO_exh": mon_value(c.case, "outletNOx_wall-fff-fluid-exhaust", "weightedAverage(NO)", float(t))}


def last_time(case):
    lt = np.nan
    f = f"{case}/log.solver"
    if os.path.exists(f):
        with open(f, "rb") as fh:
            fh.seek(max(0, os.path.getsize(f) - 400000))
            m = re.findall(rb"\nTime = ([0-9.eE+-]+)", fh.read())
            if m:
                lt = float(m[-1])
    return lt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/home/ubuntu/runs/e0/outcomes.csv")
    a = ap.parse_args()
    rows = []
    x, y, V = caseB_mesh()
    ref = foam.Case(CASEB_REF)
    mb = metricsB(ref, "0.05", x, y, V)
    mb["NO_out"] = mon_value(CASEB_REF, "outletNOxMean", "weightedAverage(NO)", 0.05)
    print("Case B ARC22 reference at 50 ms:", mb, flush=True)
    xa, Va = foam.read_scalar(f"{R}/caseA_diag/0.3075/Cx"), foam.read_scalar(f"{R}/caseA_diag/0.3075/V")
    ctrl_cache = {}
    for L in legs():
        if L["status"] == "no_fields":
            rows.append(dict(leg=L["leg"], model=L["model"], case=L["case"], status=L["status"],
                             note="no decomposed fields left on disk"))
            continue
        c = foam.Case(L["dir"])
        ts = c.times()
        if L["status"] == "running":
            ts = ts[:-1]                      # the newest save may still be written
        lt = last_time(L["dir"])
        base = dict(leg=L["leg"], model=L["model"], case=L["case"], status=L["status"], last_time_s=lt)
        if L["case"] == "B":
            for rel in (0.5, 1.0, 2.0, 10.0):
                t = min(ts, key=lambda s: abs(float(s) - (0.05 + rel * 1e-3)))
                if abs(float(t) - (0.05 + rel * 1e-3)) > 1e-7 or not c.has(t, "Qdot"):
                    continue
                m = metricsB(c, t, x, y, V)
                d = m["front"] - mb["front"]
                lost = bool(np.isnan(m["front"][0]) or m["HRR"] / mb["HRR"] < 0.1)
                rows.append({**base, "t_rel_ms": rel, "front_axis_mm": m["front"][0], "shift_axis_mm": d[0],
                             "shift_x1mm_mm": d[1], "shift_x1p8mm_mm": d[2], "HRR_ratio": m["HRR"] / mb["HRR"],
                             "dTmax_K": m["Tmax"] - mb["Tmax"], "NO_outlet_ratio": m["NO_out"] / mb["NO_out"],
                             "NO_hot_ratio": m["NO_hot"] / mb["NO_hot"], "flame_lost": lost})
                print(L["leg"], rel, {k: round(v, 3) if isinstance(v, float) else v for k, v in rows[-1].items()
                                      if k not in base}, flush=True)
        else:
            key = "caseA25_moe" if L["leg"].startswith("caseA25") else "caseA_moe"
            ctrl = CASEA_CTRL[key]
            cc = foam.Case(ctrl)
            tc, tmin = cold_pocket(L["dir"])
            tcc, _ = cold_pocket(ctrl)
            for t in ts:
                if float(t) <= 0.3 + 1e-9 or not c.has(t, "Qdot"):
                    continue
                if (ctrl, t) not in ctrl_cache:
                    ctrl_cache[(ctrl, t)] = metricsA(cc, t, xa, Va) if t in cc.times() and cc.has(t, "Qdot") else None
                mc = ctrl_cache[(ctrl, t)]
                m = metricsA(c, t, xa, Va)
                r = {**base, "t_rel_ms": round((float(t) - 0.3) * 1e3, 3), "control": os.path.basename(ctrl),
                     "cold_pocket_t_rel_ms": (tc - 0.3) * 1e3 if tc == tc else np.nan, "minT_K": tmin,
                     "control_cold_pocket_t_rel_ms": (tcc - 0.3) * 1e3 if tcc == tcc else np.nan,
                     "base_mm": m["base"], "Vhot_cm3": m["Vhot"], "HRR_W": m["HRR"], "Tmax": m["Tmax"]}
                if mc is not None:
                    r.update({"base_shift_mm": m["base"] - mc["base"], "Vhot_change": m["Vhot"] / mc["Vhot"] - 1,
                              "HRR_ratio": m["HRR"] / mc["HRR"], "dTmax_K": m["Tmax"] - mc["Tmax"],
                              "NO_hot_ratio": m["NO_hot"] / mc["NO_hot"], "NO_outlet_ratio": m["NO_exh"] / mc["NO_exh"],
                              "flame_lost": bool(m["Vhot"] < 0.1 * mc["Vhot"])})
                    q = (mc["T"] > 1500) & (m["T"] < 1000)
                    r["quenched_in_ctrl_hot_cm3"] = Va[q].sum() * WEDGE * 1e6
                    r["quenched_frac_of_ctrl_hot"] = r["quenched_in_ctrl_hot_cm3"] / mc["Vhot"]
                else:
                    r["note"] = "no control save at this time"
                rows.append(r)
                print(L["leg"], t, {k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()
                                    if k not in base}, flush=True)
    df = pd.DataFrame(rows)
    if "quenched_frac_of_ctrl_hot" in df:     # first save with a cold pocket inside the control's flame (> 1 %)
        for leg, g in df[df.case == "A"].groupby("leg"):
            hit = g[g.quenched_frac_of_ctrl_hot > 0.01]
            df.loc[g.index, "cold_pocket_in_flame_t_rel_ms"] = hit.t_rel_ms.min() if len(hit) else np.nan
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    df.to_csv(a.out, index=False, float_format="%.5g")
    print(f"wrote {a.out}: {len(df)} rows")


if __name__ == "__main__":
    main()
