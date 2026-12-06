#!/usr/bin/env python3
"""E1 stage 3 check: the default projection of the modified plug-in core (e0/libe0_v3.so, projection unset and
projection = 0 abundance) is bit-identical to the pre-E1 core (e0/libe0_v2.so) on 2000 cells drawn from the e0
field sets (Case B reference 50 ms and Case A reference 0.3 s, T >= 300 K, stratified by band), for every model
of the projection test. Prints max |dY| and max |dT| per model and writes results/e1/projection_identity.csv."""
import ctypes, os, sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); E0 = os.path.join(HERE, "..", "e0")
sys.path.insert(0, E0)
from fieldsets import load_state, reference_sets, band_of
from legs import R

MODELS = {"iter4b/ens_s0123": f"{R}/iter4b/ens_s0123", "iter5b/ens_noxb_s0123": f"{R}/iter5b/ens_noxb_s0123",
          **{f"iter4b/seed_s{i}": f"{R}/iter4b/seed_s{i}" for i in range(4)}, "iter4/elem_s0": f"{R}/iter4/elem_s0"}
D = ctypes.POINTER(ctypes.c_double); I = ctypes.POINTER(ctypes.c_int)


def lib(name):
    L = ctypes.CDLL(os.path.join(E0, name), mode=os.RTLD_LOCAL)
    L.e0_sur_load.restype = ctypes.c_void_p
    L.e0_sur_load.argtypes = [ctypes.c_char_p, ctypes.c_double, ctypes.c_int]
    L.e0_sur_advance.argtypes = [ctypes.c_void_p, ctypes.c_int, D, D, D, D, D, D, I, I]
    return L


def adv(L, h, T, P, dt, Y):
    n = len(T); Yo = np.empty_like(Y); To = np.empty(n); rc = np.empty(n, np.int32); ns = np.empty(n, np.int32)
    L.e0_sur_advance(h, n, T.ctypes.data_as(D), P.ctypes.data_as(D), dt.ctypes.data_as(D), Y.ctypes.data_as(D),
                     Yo.ctypes.data_as(D), To.ctypes.data_as(D), rc.ctypes.data_as(I), ns.ctypes.data_as(I))
    return Yo, To, rc


def main():
    rng = np.random.default_rng(0)
    T, P, DT, Y = [], [], [], []
    for case, fs, lab, d, t in reference_sets():
        if lab not in ("ref_0.05", "ref_0.3"):
            continue
        s = load_state(d, t); b = band_of(s["T"])
        for k in range(10):
            idx = np.where(b == k)[0]
            idx = rng.choice(idx, min(100, len(idx)), replace=False)
            T.append(s["T"][idx]); P.append(s["p"][idx]); Y.append(s["Y"][idx]); DT.append(np.full(len(idx), s["dt"]))
    T, P, DT, Y = (np.ascontiguousarray(np.concatenate(v), float) for v in (T, P, DT, Y))
    print(f"{len(T)} cells")
    old, new = lib("libe0_v2.so"), lib("libe0_v3.so")
    new.e0_sur_set_projection.argtypes = [ctypes.c_void_p, ctypes.c_int]
    rows = []
    for name, d in MODELS.items():
        mf = f"{d}/chemmanifold_model.txt".encode()
        ho, hn, hn0 = old.e0_sur_load(mf, 450.0, 50), new.e0_sur_load(mf, 450.0, 50), new.e0_sur_load(mf, 450.0, 50)
        new.e0_sur_set_projection(hn0, 0)
        Yo, To, rco = adv(old, ho, T, P, DT, Y)
        for lab, h in (("unset", hn), ("abundance", hn0)):
            Yn, Tn, rcn = adv(new, h, T, P, DT, Y)
            r = {"model": name, "new_core": lab, "cells": len(T), "max_abs_dY": float(np.abs(Yn - Yo).max()),
                 "max_abs_dT": float(np.abs(Tn - To).max()), "rc_mismatch": int((rcn != rco).sum()),
                 "bitwise_equal": bool(np.array_equal(Yn.view(np.uint64), Yo.view(np.uint64)) and
                                       np.array_equal(Tn.view(np.uint64), To.view(np.uint64)))}
            rows.append(r); print(r, flush=True)
    os.makedirs(os.path.join(HERE, "..", "results", "e1"), exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(HERE, "..", "results", "e1", "projection_identity.csv"), index=False)


if __name__ == "__main__":
    main()
