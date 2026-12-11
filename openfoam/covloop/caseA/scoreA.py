#!/usr/bin/env python3
"""Score Case A legs against the ARC22 control at the same times.

  python scoreA.py CONTROL_ASCII LEG_ASCII [LEG_ASCII ...] --times 0.3025 0.305 0.3075 --V V_file

Each *_ASCII is a case directory with ASCII time directories holding T Qdot OH CO NO NO2 (reconstructPar +
foamFormatConvert), and Cx (axis, x up) from writeCellCentres. Metrics per time (5 degree wedge scaled to 360):
hot volume V(T > 1500 K) [cm3], flame base = lowest x with T > 1500 K [mm], Tmax, x(OH max) [mm], OH max, CO max,
HRR = sum Qdot V [W], mean |dT| over cells hot (T > 1500 K) in either field [K], NO: volume-weighted mean over
hot cells and max [ppm by mass * 1e6], NO2 max.
"""
import argparse, os, re, sys
import numpy as np

WEDGE = 360.0 / 5.0


def rd(p):
    s = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    n = int(m.group(1))
    return np.array(s[m.end():].split(None, n)[:n], float)


def load(case, t):
    d = f"{case}/{t}"
    return {k: rd(f"{d}/{k}") for k in ("T", "Qdot", "OH", "CO", "NO", "NO2")}


def metrics(f, V, x):
    hot = f["T"] > 1500.0
    return {"Vhot_cm3": V[hot].sum() * WEDGE * 1e6, "base_mm": x[hot].min() * 1e3 if hot.any() else np.nan,
            "Tmax": f["T"].max(), "xOH_mm": x[np.argmax(f["OH"])] * 1e3, "OHmax": f["OH"].max(), "COmax": f["CO"].max(),
            "HRR_W": (f["Qdot"] * V).sum() * WEDGE,
            "NO_hot_mean_ppm": (f["NO"][hot] * V[hot]).sum() / V[hot].sum() * 1e6 if hot.any() else np.nan,
            "NO_max_ppm": f["NO"].max() * 1e6, "NO2_max_ppm": f["NO2"].max() * 1e6}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("control")
    ap.add_argument("legs", nargs="+")
    ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--V", required=True)
    ap.add_argument("--Cx", required=True)
    a = ap.parse_args()
    V, x = rd(a.V), rd(a.Cx)
    keys = ("Vhot_cm3", "base_mm", "Tmax", "xOH_mm", "OHmax", "COmax", "HRR_W", "NO_hot_mean_ppm", "NO_max_ppm", "NO2_max_ppm")
    for t in a.times:
        c = load(a.control, t)
        mc = metrics(c, V, x)
        print(f"t = {float(t):.4f} s  control ARC22: " + " ".join(f"{k} {mc[k]:.4g}" for k in keys))
        for leg in a.legs:
            if not os.path.exists(f"{leg}/{t}/T"):
                print(f"   {os.path.basename(leg)}: no data")
                continue
            f = load(leg, t)
            m = metrics(f, V, x)
            either = (f["T"] > 1500) | (c["T"] > 1500)
            dT = (np.abs(f["T"] - c["T"])[either] * V[either]).sum() / V[either].sum()
            print(f"   {os.path.basename(leg)}: " + " ".join(f"{k} {m[k]:.4g}" for k in keys)
                  + f" | mean|dT| hot {dT:.1f} K | HRR ratio {m['HRR_W'] / mc['HRR_W']:.3f} | Vhot ratio {m['Vhot_cm3'] / mc['Vhot_cm3']:.3f}"
                  + f" | NO hot mean ratio {m['NO_hot_mean_ppm'] / mc['NO_hot_mean_ppm']:.3f}")


if __name__ == "__main__":
    main()
