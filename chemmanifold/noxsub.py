"""ANNBENCH S7a: NOx sub-model ("noxsub") after a surrogate step (LOG "ANNBENCH S7", cd96b3d).

numpy twin of mechanisms/arc_gri30_nox22/arc_noxsub.c (same algorithm, same order of operations), on the ARC22
kernel through general_sampling.ARC (ctypes arc_rhs / arc_elements / arc_project). After the network step
(T0, Y0) -> (T1, Y1) over dt, only K = {NO, NO2, N2O, HCN, N2} is re-integrated: the other 17 species frozen at
Ym = (Y0 + Y1)/2, T frozen at Tm = (T0 + T1)/2, density from the ideal gas at p, Tm and the mixture (arc_rhs).
Backward Euler, simplified Newton with a 5x5 forward-difference Jacobian at each substep start, n equal substeps,
n = clamp(ceil(dt |dY_NO/dt(start)| / (0.1 max(Y_NO0, 1e-6))), 1, 50). Then arc_project onto the element totals
of Y0 and negative values set to 0. T is left to the caller.

  CNoxSub(lib)  ctypes binding of the C function (parity tests; lib built by build_c()).
"""
import ctypes
import math
import os
import subprocess

import numpy as np

from .general_sampling import ARC, ARC_DIR, P0

K_NAMES = ["NO", "NO2", "N2O", "HCN", "N2"]
REL, NO_FLOOR, NMAX, NEWTON = 0.1, 1e-6, 50, 8
FD_REL, FD_ABS, TOL_REL, TOL_ABS = 1e-7, 1e-14, 1e-10, 1e-20


def _solve(M, b):
    """Gaussian elimination with partial pivoting, the order of operations of ns_solve (C)."""
    n = len(b)
    M = [list(r) for r in M]
    b = list(b)
    for k in range(n):
        piv = k
        for i in range(k + 1, n):
            if abs(M[i][k]) > abs(M[piv][k]):
                piv = i
        if not abs(M[piv][k]) > 0.0:
            return None
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
            b[k], b[piv] = b[piv], b[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] -= f * M[k][j]
            b[i] -= f * b[k]
    for i in range(n - 1, -1, -1):
        t = b[i]
        for j in range(i + 1, n):
            t -= M[i][j] * b[j]
        b[i] = t / M[i][i]
    return b


class NoxSub:
    def __init__(self, arc=None):
        self.arc = arc or ARC()
        self.K = [self.arc.ode.index(s) for s in K_NAMES]

    def _f(self, p, y, z):
        for i, k in enumerate(self.K):
            y[k] = z[i]
        d = self.arc.rhs(y, p)
        return [d[k] for k in self.K]

    def apply(self, Y0, T0, Y1, T1, dt, p=P0):
        """Returns (Y1 with the N species re-integrated, n_sub, rc)."""
        Y0 = np.asarray(Y0, float)
        Y1 = np.array(Y1, float)
        if not dt > 0.0:
            return Y1, 0, 0
        nk, rc = len(self.K), 0
        y = np.zeros(23)
        y[:22] = 0.5 * (Y0 + Y1)
        y[22] = 0.5 * (T0 + T1)
        z = [float(Y0[k]) for k in self.K]
        f0 = self._f(p, y, z)
        r = dt * abs(f0[0]) / (REL * (z[0] if z[0] > NO_FLOOR else NO_FLOOR))
        n = math.ceil(r) if math.isfinite(r) else 1
        n = min(max(n, 1), NMAX)
        h = dt / n
        for s in range(n):
            if s > 0:
                f0 = self._f(p, y, z)
            J = [[0.0] * nk for _ in range(nk)]
            for j in range(nk):
                d = FD_REL * abs(z[j]) + FD_ABS
                zp = list(z)
                zp[j] += d
                fp = self._f(p, y, zp)
                for i in range(nk):
                    J[i][j] = (fp[i] - f0[i]) / d
            zo = list(z)
            z = [zo[i] + h * f0[i] for i in range(nk)]
            it = 0
            while it < NEWTON:
                fp = self._f(p, y, z)
                g = [-(z[i] - zo[i] - h * fp[i]) for i in range(nk)]
                M = [[(1.0 if i == j else 0.0) - h * J[i][j] for j in range(nk)] for i in range(nk)]
                g = _solve(M, g)
                if g is None:
                    rc = 1
                    break
                ok = True
                for i in range(nk):
                    z[i] += g[i]
                    if not abs(g[i]) <= TOL_REL * abs(z[i]) + TOL_ABS:
                        ok = False
                if ok:
                    break
                it += 1
            if it == NEWTON:
                rc = 1
            z = [v if v > 0.0 else 0.0 for v in z]
        el0 = self.arc.elements(Y0)
        for i, k in enumerate(self.K):
            Y1[k] = z[i]
        Y1 = np.ascontiguousarray(Y1)
        self.arc.lib.arc_project(self.arc._p(Y1), self.arc._p(np.ascontiguousarray(el0)))
        Y1 = np.where(Y1 > 0.0, Y1, 0.0)
        return Y1, n, rc


def build_c(lib):
    """Shared library with the ARC22 kernel and arc_noxsub.c (gcc -O2, as the ARC() binding)."""
    subprocess.check_call(["gcc", "-O2", "-shared", "-fPIC", "-o", lib, os.path.join(ARC_DIR, "arc_gri30_nox22.c"),
                           os.path.join(ARC_DIR, "arc_noxsub.c"), "-I", ARC_DIR, "-lm"])
    return lib


class CNoxSub:
    def __init__(self, lib):
        self.lib = ctypes.CDLL(lib)
        D = ctypes.POINTER(ctypes.c_double)
        self.lib.arc_noxsub.argtypes = [ctypes.c_double, ctypes.c_double, D, ctypes.c_double, D, ctypes.c_double,
                                        ctypes.POINTER(ctypes.c_int)]
        self._D = D

    def apply(self, Y0, T0, Y1, T1, dt, p=P0):
        Y0 = np.ascontiguousarray(Y0, float)
        Y = np.array(Y1, float)
        n = ctypes.c_int(0)
        rc = self.lib.arc_noxsub(p, dt, Y0.ctypes.data_as(self._D), T0, Y.ctypes.data_as(self._D), T1,
                                 ctypes.byref(n))
        return Y, n.value, rc
