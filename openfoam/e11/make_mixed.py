#!/usr/bin/env python3
"""E11 (LOG "E11 mixed-architecture ensemble"): write a blend-mean ensemble of E2f MoE members and ANNBENCH ResNet-FiLM
members, and check the plug-in library's ensemble step (cme_advance) against a Python reference of each member,
averaged as the C ensemble does (mean of the members' Y after one step; T from member 0's enthalpy at the mean Y).

  python make_mixed.py LIB.so OUT_DIR NOTE MEMBER_DIR [MEMBER_DIR ...]   (needs . /opt/ofb/ofenv.sh)

Member 0 must be an E2f member (moe.npz): the ensemble solves T with its NASA tables, as E9.
Writes OUT_DIR/chemmanifold_model.txt, chemmanifold_tests.txt (= member 0's file: the plug-in's on-load selftest
checks member 0 only, as for every earlier ensemble) and chemmanifold_tests_ens.txt (the ensemble's own vectors, same
format: states = all members' test states; expected = the C ensemble outputs, written only after they agree with the
Python reference on every case where all members take one step: |dY| < 1e-10, |dT| < 0.5 K, as scripts/29 and 53).
Then the written ensemble vectors are replayed through cme_advance (must match exactly) and member 0's selftest is run.
"""
import ctypes, os, shutil, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ens_dump import load, read_tests, run

lib_path, out, note, mdirs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
assert os.path.exists(os.path.join(mdirs[0], "moe.npz")), "member 0 must be an E2f MoE member"
os.makedirs(out, exist_ok=True)
SP = "H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
ens_file = os.path.join(out, "chemmanifold_model.txt")
with open(ens_file, "w") as f:
    f.write(f"chemmanifold_ensemble 1\n# {note}\nblend mean\nn_species 22\nspecies {SP}\nmembers {len(mdirs)}\n")
    for m in mdirs:
        f.write(f"member {os.path.abspath(m)}/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0\n")
shutil.copy(os.path.join(mdirs[0], "chemmanifold_tests.txt"), os.path.join(out, "chemmanifold_tests.txt"))

# states: every member's own test states (unique files only)
files = []
for m in mdirs:
    t = os.path.join(m, "chemmanifold_tests.txt")
    if open(t, "rb").read() not in [open(x, "rb").read() for x in files]:
        files.append(t)
rows = [read_tests(t) for t in files]
dt, P, T, Y = (np.concatenate([r[j] for r in rows]) for j in range(4))
N, S = Y.shape

lib = load(lib_path)
err = ctypes.create_string_buffer(512)
ens = lib.cme_load(ens_file.encode(), err, 512)
if not ens:
    sys.exit(err.value.decode())
C = run(lib, ens, dt, P, T, Y)
Cm = [run(lib, ens, dt, P, T, Y, member=i) for i in range(len(mdirs))]

# Python reference per member (single-step cases)
import cantera as ct
from chemmanifold.moe import CPUFastMoE, project_elements
from chemmanifold.annbench import BenchSurrogate
gri = ct.Solution("gri30.yaml"); g = ct.Solution(thermo="ideal-gas", species=[gri.species(x) for x in SP.split()])
A = np.array([[g.n_atoms(k, e) * g.atomic_weights[e] / g.molecular_weights[k] for k in range(S)] for e in range(g.n_elements)])
one = (C["rc"] == 0) & (T >= 450.0)
for c in Cm:
    one &= (c["n_sub"] == 1) & (c["rc"] == 0)
one &= (dt >= 1e-6)
Yp = []
for m in mdirs:
    if os.path.exists(os.path.join(m, "moe.npz")):
        R, _ = CPUFastMoE.load(os.path.join(m, "moe.npz")).rate(T[one], Y[one], dt[one])
    else:
        R = BenchSurrogate.load(m).rate(T[one], Y[one], dt[one])
    Yp.append(project_elements(Y[one], Y[one] + dt[one, None] * R, A))
Ym = np.mean(Yp, axis=0)
Tp = []
for i, j in enumerate(np.where(one)[0]):
    g.TPY = T[j], P[j], Y[j]; h = g.enthalpy_mass
    g.HPY = h, P[j], Ym[i]; Tp.append(g.T)
dY = np.abs(C["Y"][one] - Ym).max(); dT = np.abs(C["T"][one] - np.array(Tp)).max()
dYm = max(np.abs(c["Y"][one] - y).max() for c, y in zip(Cm, Yp))
spread = np.max(np.abs(np.array(Yp) - Ym), axis=0).max()
print(f"{out}: {N} states, {one.sum()} single-step for all members; C ensemble vs Python mean: max |dY| {dY:.2e}, "
      f"max |dT| {dT:.2e} K; C members vs Python members max |dY| {dYm:.2e}; member spread max |dY| {spread:.2e}")
if not (dY < 1e-10 and dT < 0.5 and dYm < 1e-10):
    sys.exit("C ensemble and Python reference disagree: ensemble test file NOT written")
tf = os.path.join(out, "chemmanifold_tests_ens.txt")
with open(tf, "w") as f:
    f.write(f"CHEMMANIFOLD_TESTS 1 {N} {S}\n")
    for i in range(N):
        v = (dt[i], P[i], T[i], *Y[i], C["T"][i], *C["Y"][i], C["flags"][i], 0.0, 0.0, 0.0, C["n_sub"][i], C["hrr"][i])
        f.write(" ".join("%.17g" % x for x in v) + "\n")
# replay
r = read_tests(tf); C2 = run(lib, ens, r[0], r[1], r[2], r[3])
tok = np.array(open(tf).read().split()[4:], float).reshape(N, -1)
ok = np.array_equal(C2["Y"], tok[:, 4 + S:4 + 2 * S]) and np.array_equal(C2["T"], tok[:, 3 + S])
rep = ctypes.create_string_buffer(1024)
nf = lib.cm_selftest(lib.cme_member(ens, 0), os.path.join(out, "chemmanifold_tests.txt").encode(), rep, 1024)
print(f"replay of {tf}: {'exact' if ok else 'MISMATCH'}; on-load selftest (member 0): {rep.value.decode()}")
sys.exit(0 if ok and nf == 0 else 1)
