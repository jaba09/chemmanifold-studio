#!/usr/bin/env python3
"""Convert userChemStep shadowDI.csv files (all processors of a leg) into the shadow.npz of scripts/25_coverage.py,
applying the COVLOOP trust criteria (docs/COVERAGE-LOOP-ROADMAP.md 5.2) to each one-step check:
  fail if |T_s - T_DI| > max(1 K, 0.3 |T_DI - T0|)
       or for OH, CO, H, O:      |Ys - Yd| > max(5e-5, 0.3 |Yd - Y0|)
       or for NO, NO2, N2O, HCN: |Ys - Yd| > max(floor, 0.3 |Yd - Y0|), floors 3e-6, 2e-7, 5e-8, 2e-6
Leg-level NO check (the per-row NO floor of 3e-6 is above typical per-step NO errors, so a systematic NO bias
passes row by row while NO drifts several-fold over a few ms): in rows with T0 > --no-tmin (1500 K) the ratio
sum(NO_s - NO_0) / sum(NO_DI - NO_0) is reported and the leg is flagged when it lies outside [--no-lo, --no-hi]
(default 0.5-2); it is stored as no_ratio / no_flag in the npz and the script can exit with status 3 when flagged
(with --no-flag-exit 1).
Comparison data only: the DI results in these files are never training pairs.
  python3 shadow_to_npz.py OUT.npz processor*/shadowDI.csv [--tmin 0] [--no-tmin 1500 --no-lo 0.5 --no-hi 2]
"""
import argparse, sys
import numpy as np

FLOORS = {"OH": 5e-5, "CO": 5e-5, "H": 5e-5, "O": 5e-5, "NO": 3e-6, "NO2": 2e-7, "N2O": 5e-8, "HCN": 2e-6}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--tmin", type=float, default=0.0)
    ap.add_argument("--no-tmin", type=float, default=1500.0, help="T0 threshold of the leg-level NO ratio [K]")
    ap.add_argument("--no-lo", type=float, default=0.5)
    ap.add_argument("--no-hi", type=float, default=2.0)
    ap.add_argument("--no-flag-exit", type=int, default=0, help="1: exit status 3 when the NO ratio is flagged")
    a = ap.parse_args()
    T, Y, P, species = [], [], [], None
    no_s, no_d, n_skip = 0.0, 0.0, 0
    for path in a.csv:
        with open(path) as f:
            head = f.readline().strip().split(",")
        d = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        if not len(d):
            continue
        col = {n: i for i, n in enumerate(head)}
        sp = [n[3:] for n in head if n.startswith("Y0_")]
        species = species or sp
        d = d[d[:, col["time"]] >= a.tmin]
        Y0 = d[:, [col["Y0_" + s] for s in sp]]
        Ys = d[:, [col["Ys_" + s] for s in sp]]
        Yd = d[:, [col["Yd_" + s] for s in sp]]
        T0, Ts, Td = d[:, col["T"]], d[:, col["T_surrogate"]], d[:, col["T_DI"]]
        skip = Td < 0                       # plug-in: ARC22 reference solve skipped (FP exception / non-finite state)
        bad = skip | (np.abs(Ts - Td) > np.maximum(1.0, 0.3 * np.abs(Td - T0)))
        for s, fl in FLOORS.items():
            if s in sp:
                k = sp.index(s)
                bad |= np.abs(Ys[:, k] - Yd[:, k]) > np.maximum(fl, 0.3 * np.abs(Yd[:, k] - Y0[:, k]))
        T.append(T0); Y.append(Y0); P.append(~bad)
        if "NO" in sp:
            k, hot = sp.index("NO"), (T0 > a.no_tmin) & ~skip
            no_s += float((Ys[hot, k] - Y0[hot, k]).sum()); no_d += float((Yd[hot, k] - Y0[hot, k]).sum())
        n_skip += int(skip.sum())
    T, Y, P = np.concatenate(T), np.concatenate(Y), np.concatenate(P)
    ratio = no_s / no_d if no_d != 0 else float("nan")
    flag = not (a.no_lo <= ratio <= a.no_hi)
    np.savez(a.out, T=T, Y=Y, species=np.array(species), no_ratio=ratio, no_flag=flag, **{"pass": P})
    print(f"{len(T)} shadow checks, {100 * (1 - P.mean()):.1f} % fail -> {a.out}"
          + (f" ({n_skip} skipped reference solves counted as fails)" if n_skip else ""))
    print(f"NO (T0 > {a.no_tmin:g} K): sum MoE / sum DI increment {ratio:.3f} "
          f"{'FLAGGED (outside ' + str(a.no_lo) + '-' + str(a.no_hi) + ')' if flag else 'ok'}")
    if flag and a.no_flag_exit:
        sys.exit(3)


if __name__ == "__main__":
    main()
