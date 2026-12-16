#!/usr/bin/env python3
"""E11: run an ensemble file through a built plug-in library (ctypes on libuserChemStep.so, C symbols cme_*/cm_*) and
dump every output, for bit-identity checks between builds (one library per process: both register the same OpenFOAM
types). States = the rows of the given chemmanifold_tests.txt files. Also prints cm_selftest of member 0.

  python ens_dump.py LIB.so ENSEMBLE_FILE OUT.npz TESTS_FILE [TESTS_FILE ...]   (needs . /opt/ofb/ofenv.sh)
"""
import ctypes, sys
import numpy as np

dp = ctypes.POINTER(ctypes.c_double)


class CmOptions(ctypes.Structure):
    _fields_ = [("T_freeze", ctypes.c_double), ("max_substeps", ctypes.c_int), ("ood_action", ctypes.c_int),
                ("T_margin", ctypes.c_double), ("y_margin", ctypes.c_double), ("p_tol", ctypes.c_double),
                ("check_ood", ctypes.c_int)]


class CmInfo(ctypes.Structure):
    _fields_ = [("flags", ctypes.c_uint), ("n_sub", ctypes.c_int), ("dt_sub", ctypes.c_double),
                ("Z", ctypes.c_double), ("manifold_ratio", ctypes.c_double), ("data_ratio", ctypes.c_double),
                ("hrr", ctypes.c_double), ("T_out", ctypes.c_double)]


def read_tests(path):
    tok = open(path).read().split()
    n, Ns = int(tok[2]), int(tok[3])
    a = np.array(tok[4:], float).reshape(n, 3 + Ns + 1 + Ns + 6)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3:3 + Ns], Ns


def load(lib_path):
    lib = ctypes.CDLL(lib_path)
    lib.cme_load.restype = ctypes.c_void_p
    lib.cme_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    lib.cme_member.restype = ctypes.c_void_p
    lib.cme_member.argtypes = [ctypes.c_void_p, ctypes.c_int]
    lib.cm_default_options.argtypes = [ctypes.POINTER(CmOptions)]
    lib.cme_advance.argtypes = [ctypes.c_void_p, ctypes.POINTER(CmOptions), dp, ctypes.c_double, ctypes.c_double,
                                ctypes.c_double, ctypes.POINTER(CmInfo), dp]
    lib.cm_advance.argtypes = [ctypes.c_void_p, ctypes.POINTER(CmOptions), dp, ctypes.c_double, ctypes.c_double,
                               ctypes.c_double, ctypes.POINTER(CmInfo)]
    lib.cm_selftest.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int]
    return lib


def run(lib, ens, dt, P, T, Y, member=None):
    o = CmOptions(); lib.cm_default_options(ctypes.byref(o))
    n, Ns = Y.shape
    Yo, To, hrr, fl, ns, rc = np.zeros((n, Ns)), np.zeros(n), np.zeros(n), np.zeros(n, int), np.zeros(n, int), np.zeros(n, int)
    for i in range(n):
        y = np.ascontiguousarray(Y[i], float).copy(); inf = CmInfo(); sp = ctypes.c_double(0.0)
        if member is None:
            rc[i] = lib.cme_advance(ens, ctypes.byref(o), y.ctypes.data_as(dp), T[i], P[i], dt[i], ctypes.byref(inf), ctypes.byref(sp))
        else:
            rc[i] = lib.cm_advance(lib.cme_member(ens, member), ctypes.byref(o), y.ctypes.data_as(dp), T[i], P[i], dt[i], ctypes.byref(inf))
        Yo[i], To[i], hrr[i], fl[i], ns[i] = y, inf.T_out, inf.hrr, inf.flags, inf.n_sub
    return dict(Y=Yo, T=To, hrr=hrr, flags=fl, n_sub=ns, rc=rc)


if __name__ == "__main__":
    libp, ensf, out, tests = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    lib = load(libp)
    err = ctypes.create_string_buffer(512)
    ens = lib.cme_load(ensf.encode(), err, 512)
    if not ens:
        sys.exit(err.value.decode())
    rows = [read_tests(t) for t in tests]
    dt, P, T, Y = (np.concatenate([r[j] for r in rows]) for j in range(4))
    r = run(lib, ens, dt, P, T, Y)
    rep = ctypes.create_string_buffer(1024)
    tf = ensf.rsplit("/", 1)[0] + "/chemmanifold_tests.txt"
    nf = lib.cm_selftest(lib.cme_member(ens, 0), tf.encode(), rep, 1024)
    print(f"{libp}: {len(T)} states; selftest member 0 ({tf}): {rep.value.decode()}")
    np.savez(out, dt=dt, P=P, T_in=T, Y_in=Y, selftest=rep.value.decode(), **r)
