#!/usr/bin/env python3
"""ANN benchmark: export a latent-ODE / ResNet-FiLM model to the C core and write its selftest file.

  python scripts/53_annbench_export.py MODEL_DIR PAIRS.npz [--n 300] [--seed 0]
Writes MODEL_DIR/chemmanifold_model.txt (arch bench_latent / bench_resfilm) and chemmanifold_tests.txt (for the
plug-in's on-load selftest). The C results (standalone gcc build, cm_make_tests.c) are checked against the
PyTorch model on every single-step case before the test file is written: |dY| < 1e-10, |dT| < 0.5 K.
"""
import argparse, os, subprocess, sys, tempfile
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import numpy as np
from chemmanifold.annbench import BenchSurrogate, write_bench_core
from chemmanifold.moe import project_elements

ap = argparse.ArgumentParser()
ap.add_argument("model_dir"); ap.add_argument("pairs")
ap.add_argument("--n", type=int, default=300); ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
s = BenchSurrogate.load(a.model_dir)
model_txt = os.path.join(a.model_dir, "chemmanifold_model.txt")
A = write_bench_core(model_txt, s)
d = np.load(a.pairs, allow_pickle=True)
rng = np.random.default_rng(a.seed)
T, Y, dt = d["T"], d["Y"], d["dt"]
edges = np.quantile(T, np.linspace(0, 1, 9))
pick = np.concatenate([rng.choice(np.where((T >= lo) & (T <= hi))[0], a.n // 8, replace=True)
                       for lo, hi in zip(edges[:-1], edges[1:])])
Tc, Yc, dtc = T[pick], Y[pick], dt[pick]
Tc = np.concatenate([Tc, Tc[:5]]); Yc = np.concatenate([Yc, Yc[:5]])
dtc = np.concatenate([dtc, np.full(5, 3.0 * s.cfg.dt_max)])          # sub-stepping cases
N, S = Yc.shape
with tempfile.TemporaryDirectory() as tmp:
    exe = os.path.join(tmp, "cm_make_tests")
    subprocess.check_call(["gcc", "-O2", "-I", f"{ROOT}/fluent/udf", "-o", exe, f"{ROOT}/fluent/udf/cm_make_tests.c",
                           f"{ROOT}/fluent/udf/chemmanifold_core.c", "-lm"])
    st = os.path.join(tmp, "states.txt")
    with open(st, "w") as f:
        f.write(f"{N} {S}\n")
        for i in range(N):
            f.write(" ".join("%.17g" % v for v in (dtc[i], 101325.0, Tc[i], *Yc[i])) + "\n")
    tests = os.path.join(a.model_dir, "chemmanifold_tests.txt")
    subprocess.check_call([exe, model_txt, st, tests + ".tmp"])
o = np.loadtxt(tests + ".tmp", skiprows=1)
T_out, Y_out, n_sub = o[:, 3 + S], o[:, 4 + S:4 + 2 * S], o[:, -2].astype(int)
one = (n_sub == 1) & (Tc >= s.cfg.T_frozen)
import cantera as ct
sp = [str(x) for x in d["species"]]
gri = ct.Solution("gri30.yaml"); g = ct.Solution(thermo="ideal-gas", species=[gri.species(x) for x in sp])
Yn = project_elements(Yc[one], Yc[one] + dtc[one, None] * s.rate(Tc[one], Yc[one], dtc[one]), A)
Tn = []
for i, j in enumerate(np.where(one)[0]):
    g.TPY = Tc[j], 101325.0, Yc[j]; h = g.enthalpy_mass
    g.HPY = h, 101325.0, Yn[i]; Tn.append(g.T)
dY = np.abs(Y_out[one] - Yn).max(); dT = np.abs(T_out[one] - np.array(Tn)).max()
print(f"{s.cfg.family}: {N} cases, {one.sum()} single-step checked vs PyTorch: max |dY| {dY:.2e}, max |dT| {dT:.2e} K")
if not (dY < 1e-10 and dT < 0.5):
    os.remove(tests + ".tmp")
    sys.exit("C core and PyTorch disagree: test file NOT written")
os.replace(tests + ".tmp", tests)
print(f"wrote {model_txt} and {tests}")
