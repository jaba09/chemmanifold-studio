"""Minimal OpenFOAM field readers for E0 (ASCII or binary, reconstructed or decomposed; read only)."""
import os, re, glob
import numpy as np

_HDR = re.compile(rb"internalField\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)\s*\n?\s*\(")
_UNI = re.compile(rb"internalField\s+uniform\s+([-\d.eE+]+)")
_LBL = re.compile(rb"\n(\d+)\s*\n?\s*\(")


def _is_binary(b):
    m = re.search(rb"format\s+(\w+);", b[:2000])
    return m is not None and m.group(1) == b"binary"


def read_scalar(path, n_expected=None):
    b = open(path, "rb").read()
    m = _HDR.search(b)
    if m:
        n = int(m.group(1))
        if _is_binary(b):
            return np.frombuffer(b, "<f8", n, m.end()).copy()
        return np.array(b[m.end():].split(None, n)[:n], float)
    u = _UNI.search(b)
    if u is None:
        raise ValueError(f"cannot parse {path}")
    v = float(u.group(1))
    return np.full(n_expected, v) if n_expected else v


def read_labels(path):
    b = open(path, "rb").read()
    hdr_end = b.find(b"\\*---") if False else b.find(b"// * * ")
    m = _LBL.search(b, hdr_end if hdr_end > 0 else 0)
    n = int(m.group(1))
    if _is_binary(b):
        return np.frombuffer(b, "<i4", n, m.end()).copy()
    return np.array(b[m.end():].split(None, n)[:n], int)


def deltaT(tdir):
    s = open(os.path.join(tdir, "uniform", "time")).read()
    return float(re.search(r"\bdeltaT\s+([0-9eE+.\-]+);", s).group(1))


class Case:
    """A decomposed case: fields at time t gathered to global cell order via cellProcAddressing."""

    def __init__(self, case):
        self.case = case
        self.procs = sorted(glob.glob(os.path.join(case, "processor*")), key=lambda p: int(p.split("processor")[-1]))
        self.addr = [read_labels(os.path.join(p, "constant", "polyMesh", "cellProcAddressing")) for p in self.procs]
        self.n = int(sum(len(a) for a in self.addr))

    def times(self):
        p0 = self.procs[0]
        ts = [d for d in os.listdir(p0) if re.match(r"^\d+(\.\d+)?(e-?\d+)?$", d)]
        return sorted(ts, key=float)

    def has(self, t, name):
        return all(os.path.exists(os.path.join(p, t, name)) for p in self.procs)

    def field(self, t, name):
        out = np.empty(self.n)
        for p, a in zip(self.procs, self.addr):
            out[a] = read_scalar(os.path.join(p, t, name), len(a))
        return out

    def dt(self, t):
        return deltaT(os.path.join(self.procs[0], t))
