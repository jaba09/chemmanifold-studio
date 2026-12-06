"""ctypes wrapper of libe0.so (plug-in surrogate advance + FD Jacobian; ARC22 CVODES step + sensitivities)."""
import ctypes, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NS = 22
_L = ctypes.CDLL(os.path.join(HERE, os.environ.get("E0_LIB", "libe0_v2.so")))   # libe0_v3.so: E1 projection option
_D = ctypes.POINTER(ctypes.c_double)
_I = ctypes.POINTER(ctypes.c_int)
_L.e0_sur_load.restype = ctypes.c_void_p
_L.e0_sur_load.argtypes = [ctypes.c_char_p, ctypes.c_double, ctypes.c_int]
for f in ("e0_sur_dt_max", "e0_sur_dt_min"):
    getattr(_L, f).restype = ctypes.c_double
    getattr(_L, f).argtypes = [ctypes.c_void_p]
_L.e0_sur_n_members.argtypes = [ctypes.c_void_p]
_L.e0_sur_advance.argtypes = [ctypes.c_void_p, ctypes.c_int, _D, _D, _D, _D, _D, _D, _I, _I]
_L.e0_sur_jac.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, _D, ctypes.c_double,
                          ctypes.c_double, _D]
_L.e0_sur_enthalpy.restype = ctypes.c_double
_L.e0_sur_enthalpy.argtypes = [ctypes.c_void_p, _D, ctypes.c_double]
_L.e0_arc_step.argtypes = [ctypes.c_double, ctypes.c_double, _D, _D, ctypes.c_double, ctypes.c_double, ctypes.c_int, _D]
_L.e0_arc_h_cp.argtypes = [ctypes.c_double, _D, _D]
_L.arc_elements.argtypes = [_D, _D]
_L.arc_project.argtypes = [_D, _D]


def _p(a, t=_D):
    return a.ctypes.data_as(t)


class Surrogate:
    def __init__(self, path, T_freeze=450.0, max_substeps=50, projection=None):
        self.path = path
        self.h = _L.e0_sur_load(path.encode(), T_freeze, max_substeps)
        if not self.h:
            raise RuntimeError(f"cannot load {path}")
        if projection is not None:   # 0 abundance (default), 1 uniform, 2 clip; libe0_v3.so only
            _L.e0_sur_set_projection.argtypes = [ctypes.c_void_p, ctypes.c_int]
            _L.e0_sur_set_projection(self.h, int(projection))
        self.n_members = _L.e0_sur_n_members(self.h)
        self.dt_min, self.dt_max = _L.e0_sur_dt_min(self.h), _L.e0_sur_dt_max(self.h)

    def advance(self, T, P, dt, Y):
        n = len(T)
        T, P, dt = (np.ascontiguousarray(np.broadcast_to(v, (n,)), float) for v in (T, P, dt))
        Y = np.ascontiguousarray(Y, float)
        Yo, To = np.empty_like(Y), np.empty(n)
        rc, ns = np.empty(n, np.int32), np.empty(n, np.int32)
        _L.e0_sur_advance(self.h, n, _p(T), _p(P), _p(dt), _p(Y), _p(Yo), _p(To), _p(rc, _I), _p(ns, _I))
        return Yo, To, rc, ns

    def jac(self, T, P, dt, Y, rel=1e-6, dabs=1e-12):
        Y = np.ascontiguousarray(Y, float)
        J = np.empty((NS, NS))
        rc = _L.e0_sur_jac(self.h, T, P, dt, _p(Y), rel, dabs, _p(J))
        return J if rc == 0 else None


def arc_step(p, dt, Y, T, rtol=1e-8, atol=1e-14, sens=False):
    y0 = np.ascontiguousarray(np.append(Y, T), float)
    y1 = np.empty(NS + 1)
    S = np.empty((NS + 1, NS + 1)) if sens else np.empty(1)
    rc = _L.e0_arc_step(p, dt, _p(y0), _p(y1), rtol, atol, int(sens), _p(S))
    return rc, y1, (S if sens else None)


def arc_h_cp(T):
    h, cp = np.empty(NS), np.empty(NS)
    _L.e0_arc_h_cp(T, _p(h), _p(cp))
    return h, cp


def arc_elements(Y):
    Y = np.ascontiguousarray(Y, float)
    e = np.empty(4)
    _L.arc_elements(_p(Y), _p(e))
    return e


def arc_project(Y, el0, A22):
    """as chemmanifold.general_sampling.ARC.project (C projection, then non-negative active-set fix)."""
    Y = np.array(Y, float)
    el0 = np.ascontiguousarray(el0, float)
    _L.arc_project(_p(Y), _p(el0))
    if Y.min() < -1e-14:
        for _ in range(8):
            Y = np.maximum(Y, 0.0)
            r = A22 @ Y - el0
            w = Y + 1e-15
            lam = np.linalg.solve((A22 * w) @ A22.T + 1e-24 * np.eye(4), r)
            Y = Y - w * (lam @ A22)
        Y = np.maximum(Y, 0.0)
    return Y


def arc_A22():
    A = np.zeros((4, NS))
    for k in range(NS):
        e = np.zeros(NS); e[k] = 1.0
        A[:, k] = arc_elements(e)
    return A


def arc_onestep(p, dt, Y, T, sens=False, rtol=1e-8, atol=1e-14):
    """ARC22 one step as scripts/34 _arc: BDF (CVODES) from (Y, T), then element projection of max(Y, 0).
    Returns (rc, Y_out projected, T_out, S or None)."""
    rc, y1, S = arc_step(p, dt, Y, T, rtol=rtol, atol=atol, sens=sens)
    if rc != 0:
        return rc, None, None, None
    return 0, arc_project(np.maximum(y1[:NS], 0.0), arc_elements(Y), arc_A22.A), y1[NS], S


arc_A22.A = arc_A22()


def arc_jacY(p, dt, Y, T, rtol=1e-8, atol=1e-14):
    """ARC22 one-step Jacobian dY'/dY at fixed (h, p) (22 x 22): sensitivities S of (Y, T) chained with
    dT0/dY_k = -h_k / cp. Projection derivative not included (removed afterwards by the null(A) compression)."""
    rc, Yo, To, S = arc_onestep(p, dt, Y, T, sens=True, rtol=rtol, atol=atol)
    if rc != 0:
        return rc, None, None, None
    h, cpk = arc_h_cp(T)
    cp = float(Y @ cpk)
    dT = -h / cp
    J = S[:NS, :NS] + np.outer(S[:NS, NS], dT)
    return 0, J, Yo, To
