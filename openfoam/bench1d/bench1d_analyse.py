#!/usr/bin/env python3
"""Analyse a 1D bench case from its run-time function objects (make_case_1d.py writes them):
  postProcessing/integ/*/volFieldValue.dat  volIntegrate(Qdot, CH4, T) every step
  postProcessing/Tmax/*/fieldMinMax.dat     max T and its location every step
Output CASE/bench1d.csv (t, y_front, Tmax, y_Tmax, HRR_int) on a uniform 1e-5 s grid, and a one-line summary
(JSON) on stdout.
premixed: y_front = int(Y_CH4 dy) / Y_CH4,u (the fuel-consumption front position measured from the inlet; for a
          steady-shape front its time derivative is the lab-frame front velocity). S_L = u_in - dy_front/dt
          (least-squares slope over t >= --from, default the late half).
HRR_int  = int(Qdot dy) [W/m2] (the 1D cell volume is dz^2 * dy).
Usage: python3 bench1d_analyse.py CASE [--from T0]"""
import glob, json, os, re, sys
import numpy as np


def read_dat(case, fo, fname):
    rows = []
    for f in sorted(glob.glob(os.path.join(case, "postProcessing", fo, "*", fname)), key=lambda f: float(f.split(os.sep)[-2])):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.replace("(", " ").replace(")", " ").split())
    return rows


def analyse(case, t_from=None, grid=1e-5):
    info = open(os.path.join(case, "CASE_INFO.txt")).read().strip()
    premixed = info.startswith("premixed")
    res = float(re.search(r"cells \d+ at ([\d.eE+-]+) m", info).group(1))
    end = float(re.search(r"end ([\d.eE+-]+) s", info).group(1))
    A = res * res
    I = np.array([[float(x) for x in r[:4]] for r in read_dat(case, "integ", "volFieldValue.dat")])
    M = read_dat(case, "Tmax", "fieldMinMax.dat")
    M = np.array([[float(r[0]), float(r[6]), float(r[8])] for r in M])  # t, Tmax, y(Tmax)
    _, k = np.unique(I[:, 0], return_index=True); I = I[k]
    _, k = np.unique(M[:, 0], return_index=True); M = M[k]
    tg = np.arange(grid, min(I[-1, 0], M[-1, 0]) + 0.5 * grid, grid)
    hrr = np.interp(tg, I[:, 0], I[:, 1]) / A
    if premixed:
        Yu = float(re.search(r"Y_CH4_u ([\d.eE+-]+)", info).group(1))
        yf = np.interp(tg, I[:, 0], I[:, 2]) / A / Yu
    else:
        yf = np.full_like(tg, np.nan)
    Tm = np.interp(tg, M[:, 0], M[:, 1]); yT = np.interp(tg, M[:, 0], M[:, 2])
    np.savetxt(os.path.join(case, "bench1d.csv"), np.c_[tg, yf, Tm, yT, hrr], delimiter=",", comments="",
               header="t,y_front,Tmax,y_Tmax,HRR_int_W_m2", fmt="%.6g")
    out = {"case": os.path.basename(os.path.abspath(case)), "info": info, "t_last": float(I[-1, 0]),
           "complete": bool(I[-1, 0] >= end * (1 - 1e-6))}
    if premixed:
        uin = float(re.search(r"u_in ([\d.]+)", info).group(1))
        t0 = t_from if t_from is not None else 0.5 * tg[-1]
        m = tg >= t0
        v = np.polyfit(tg[m], yf[m], 1)[0]
        out.update(uin=uin, fit_from=float(t0), drift=float(v), S_L=float(uin - v),
                   y_front_end=float(yf[-1]), Tmax_end=float(Tm[-1]))
    else:
        dt = I[1:, 0] - I[:-1, 0]
        Q = float(np.sum(0.5 * (I[1:, 1] + I[:-1, 1]) * dt) / A)  # J/m2
        out.update(Tmax_peak=float(Tm.max()), t_Tmax_peak=float(tg[Tm.argmax()]), Tmax_end=float(Tm[-1]),
                   HRR_int_end=float(hrr[-1]), Q_int_J_m2=Q,
                   **{"HRR_int_%gms" % (t * 1e3): float(np.interp(t, tg, hrr)) for t in (1e-3, 2e-3, 5e-3, 1e-2)},
                   **{"Tmax_%gms" % (t * 1e3): float(np.interp(t, tg, Tm)) for t in (1e-3, 2e-3, 5e-3, 1e-2)})
    return out


if __name__ == "__main__":
    t0 = float(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else None
    print(json.dumps(analyse(sys.argv[1], t0)))
