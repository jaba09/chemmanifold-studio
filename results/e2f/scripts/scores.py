"""E2f scorers = results/e2/diag d1b (full-subset loss on the 200k rng-0 pairs) and d3b (own-flame median NN distance,
1400-2400 K) for E2 r0..r3 and E2f c0..c3 (+ c0123 distance). Read-only on models and flames."""
import os, sys
sys.path.insert(0, "/home/ubuntu/e0-wt/e0"); sys.path.insert(0, "/home/ubuntu/e0-wt")
os.environ.setdefault("E0_LIB", "libe0_v3.so")
import numpy as np, pandas as pd, cantera as ct
from scipy.spatial import cKDTree
from chemmanifold.moe import raw_features, _silu, BC_LAMBDA
import foam
from legs import SP
COV = "/home/ubuntu/runs/covloop"; OUT = "/home/ubuntu/runs/e2f/diag"
SKEL = "/home/ubuntu/e0-wt/mechanisms/arc_gri30_nox22/gri30_skel43.yaml"
MODELS = {**{f"r{i}": f"/home/ubuntu/runs/e2/models/r{i}" for i in range(4)}, **{f"c{i}": f"/home/ubuntu/runs/e2f/models/c{i}" for i in range(4)}}
FLAMES = {**{f"r{i}": f"/home/ubuntu/runs/e2/diag/bench/r{i}_p10/0.01" for i in range(4)},
          **{f"c{i}": f"/home/ubuntu/runs/e2f/bench/c{i}_p10/0.01" for i in range(4)},
          "c0123": "/home/ubuntu/runs/e2f/bench/c0123_p10/0.01", "arc22": "/home/ubuntu/runs/h9/arc22_p10_ref/0.01"}
D = {k: [] for k in ("T", "Y", "dt", "dY")}
for it in (1, 2, 3, 4, 6):
    d = np.load(f"{COV}/iter{it}/pairs_seeded.npz", allow_pickle=True)
    for k in D: D[k].append(d[k])
D = {k: np.concatenate(v) for k, v in D.items()}
R = D["dY"] / D["dt"][:, None]; R_mu, R_sd = R.mean(0), np.where(R.std(0) > 0, R.std(0), 1.0)
bc = lambda Y: ((np.maximum(Y, 0) + 1e-8) ** BC_LAMBDA - 1) / BC_LAMBDA
inc_rms = np.sqrt(np.mean((bc(D["Y"] + D["dY"]) - bc(D["Y"])) ** 2, 0))
gas = ct.Solution(SKEL); idx = [gas.species_index(s) for s in SP]
co = np.array([gas.species(k).thermo.coeffs for k in idx]); Wk = gas.molecular_weights[idx]
def h_mass(T):
    T = T[:, None]; c = np.where((T > co[:, 0])[..., None], co[None, :, 1:8], co[None, :, 8:15])
    hRT = c[..., 0] + c[..., 1] * T / 2 + c[..., 2] * T ** 2 / 3 + c[..., 3] * T ** 3 / 4 + c[..., 4] * T ** 4 / 5 + c[..., 5] / T
    return hRT * ct.gas_constant * T / Wk
q_all = np.concatenate([-(h_mass(D["T"][c:c + 200000]) * R[c:c + 200000]).sum(1) for c in range(0, len(R), 200000)])
q_rms = np.sqrt(np.mean(q_all ** 2))
A = np.array([[gas.n_atoms(k, e) * gas.atomic_weight(e) / gas.molecular_weights[k] for k in idx] for e in range(gas.n_elements)])
A = A[np.abs(A).sum(1) > 0]
sel = np.sort(np.random.default_rng(0).choice(len(D["T"]), 200000, replace=False))
T, Y, dt, dY = (D[k][sel] for k in ("T", "Y", "dt", "dY")); Rs = (R[sel] - R_mu) / R_sd; q = q_all[sel]; h = h_mass(T)
ref = bc(Y + dY); scale = np.abs(ref - bc(Y)) + 0.01 * inc_rms
hub = lambda r: np.where(np.abs(r) < 1, r ** 2, 2 * np.abs(r) - 1)
rows = []
for name, md in MODELS.items():
    a = np.load(f"{md}/moe.npz"); nl = int(a["n_layers"][0])
    xs = (raw_features(T, Y) - a["x_mu"]) / a["x_sd"]; ls = ((np.log10(dt) - a["ldt"][0]) / a["ldt"][1])[:, None]
    z = _silu(xs @ a["r_W0"].T + a["r_b0"]) @ a["r_W1"].T + a["r_b1"]
    o = np.argsort(-z, 1)[:, :2]; zz = np.take_along_axis(z, o, 1); u = np.clip((zz[:, 0] - zz[:, 1]) / a["cfg"][0], 0, 1)
    w2 = 0.25 * (1 - u) ** 2 * (2 + u); w1 = 1 - w2; Rp = np.zeros_like(Rs)
    for k in range(6):
        for w, kk in ((w1, o[:, 0]), (w2, o[:, 1])):
            m = kk == k
            if m.any():
                hh = np.concatenate([xs[m], ls[m]], 1)
                for j in range(nl):
                    hh = hh @ a[f"e{k}_W{j}"].T + a[f"e{k}_b{j}"]; hh = _silu(hh) if j < nl - 1 else hh
                Rp[m] += w[m, None] * hh
    glob = (((Rp - R_mu) / R_sd - Rs) ** 2).mean()
    Yn = Y + dt[:, None] * Rp
    state = hub((bc(Yn) - ref) / scale).mean() + ((np.maximum(-Yn, 0) * 1e4) ** 2).mean()
    hrr = hub((-(h * Rp).sum(1) - q) / (np.abs(q) + 0.01 * q_rms)).mean()
    num = ((Rp @ A.T) ** 2).sum(1); den = ((np.abs(Rp) @ np.abs(A).T) ** 2).sum(1) + 1e-30; elem = (num / den).mean()
    top1 = o[:, 0]; km = np.linalg.norm(xs[:, None] - a["centroids"][None], axis=-1).argmin(1); act = T >= 450
    rows.append({"model": name, "glob": glob, "state": state, "hrr": hrr, "elem": elem,
                 "total": glob + 0.05 * state + 20 * hrr + 10 * elem,
                 "router_top1_eq_kmeans": (top1[act] == km[act]).mean(), "frac_blended": (u[act] < 1).mean(),
                 "margin_med": np.median((zz[:, 0] - zz[:, 1])[act])})
L = pd.DataFrame(rows)
a = np.load(f"{MODELS['r0']}/moe.npz"); f = lambda T_, Y_: (raw_features(T_, Y_) - a["x_mu"]) / a["x_sd"]
tree = cKDTree(f(T, Y)); dist = {}
for name, d in FLAMES.items():
    if not os.path.isdir(d): continue
    Tf = foam.read_scalar(f"{d}/T"); Yf = np.maximum(np.stack([foam.read_scalar(f"{d}/{s}", len(Tf)) for s in SP], 1), 0)
    m = (Tf >= 1400) & (Tf < 2400); dd, _ = tree.query(f(Tf[m], Yf[m])); dist[name] = np.median(dd)
L["own_flame_dNN_1400_2400"] = L.model.map(dist)
L.to_csv(f"{OUT}/scores_models.csv", index=False)
pd.Series(dist, name="dNN_1400_2400").to_csv(f"{OUT}/flame_distance.csv")
print(L.round(4).to_string()); print(dist)
