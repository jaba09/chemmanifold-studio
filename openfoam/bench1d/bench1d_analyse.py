#!/usr/bin/env python3
"""Analyse a 1D bench case (ASCII fields): front position (T = (Tu+Tb)/2 from the fresh side) and S_L for
premixed; peak T and position for mixlayer. Optionally compare with a reference case (ARC22).
Usage: python3 bench1d_analyse.py CASE [REF_CASE]  -> CASE/bench1d.csv and a printed summary."""
import os, re, sys
import numpy as np


def read_field(d, name):
    txt = open(os.path.join(d, name)).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if m:
        return np.array(m.group(2).split(), float)
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", txt)
    return np.array([float(m.group(1))])


def times(case):
    out = []
    for n in os.listdir(case):
        try:
            t = float(n)
        except ValueError:
            continue
        if os.path.exists(os.path.join(case, n, "T")):
            out.append((t, n))
    return sorted(out)


def analyse(case):
    info = open(os.path.join(case, "CASE_INFO.txt")).read()
    premixed = info.startswith("premixed")
    res = float(re.search(r"cells \d+ at ([\d.eE+-]+) m", info).group(1))
    rows = []
    for t, n in times(case):
        T = read_field(os.path.join(case, n), "T")
        y = (np.arange(T.size) + 0.5) * res
        if premixed:
            Tu, Tb = T[0], T.max()
            Tm = 0.5 * (Tu + Tb)
            i = int(np.argmax(T > Tm))
            yf = y[i - 1] + (Tm - T[i - 1]) / (T[i] - T[i - 1]) * res if i > 0 else np.nan
            rows.append((t, yf, Tb))
        else:
            i = int(np.argmax(T))
            rows.append((t, y[i], T[i]))
    rows = np.array(rows)
    np.savetxt(os.path.join(case, "bench1d.csv"), rows, delimiter=",", comments="",
               header="t,y_front_or_peak,Tmax")
    return premixed, rows, info


def main():
    case = sys.argv[1]
    premixed, r, info = analyse(case)
    print(info.strip())
    if premixed and len(r) > 4:
        late = r[len(r) // 2:]
        v = np.polyfit(late[:, 0], late[:, 1], 1)[0]
        uin = float(re.search(r"u_in ([\d.]+)", info).group(1))
        print("front drift (lab frame) %.4f m/s over t >= %.4f s; S_L = u_in - drift = %.4f m/s" % (v, late[0, 0], uin - v))
    else:
        print("t, y_peak, Tmax (last 5):\n", r[-5:])
    if len(sys.argv) > 2:
        _, rr, _ = analyse(sys.argv[2])
        n = min(len(r), len(rr))
        print("vs reference: dy = %s m, dTmax = %s K (last 5 writes)" % (np.round(r[n - 5:n, 1] - rr[n - 5:n, 1], 6),
              np.round(r[n - 5:n, 2] - rr[n - 5:n, 2], 1)))


if __name__ == "__main__":
    main()
