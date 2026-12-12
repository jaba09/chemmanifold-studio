#!/usr/bin/env python3
"""E8 scoring (docs/experiments/LOG.md section "E8"). Read-only on models, flames and legs.

  python scripts/46_e8_score.py [OUT_DIR=results/e8]

- bench x = S_L / 0.356314 - 1 (bench premixed phi 1.0, /home/ubuntu/runs/e8/bench/<name>_p10/summary.json);
- own-flame median NN distance, cells 1400-2400 K: the E2f scorer (results/e2f/scripts/scores.py = results/e2/diag d3b):
  features standardised with r0's x_mu/x_sd, tree on 200k rng(0) training states, here the e_i training set (D6 minus
  300k rng 0, plus pairs_e8.npz; identical for e0..e3);
- one-step band HRR bias beta on the ARC22 bench flame (results/e2/diag d23 set b: projected one-step rate at the bench
  dt vs the cached H9 ARC22 one-step, rho-weighted band sums), for e0..e3 and the paired E2f c0..c3;
- Case B 2 ms legs (leg_gate.py: max front shift, final HRR ratio; fail = shift > 1 mm or HRR < 0.5);
- Spearman(own-flame distance, |x|) over r0..r7, c0..c3, e0..e3.
Writes e8_models.csv, e8_bands.csv, e8_metrics.json, e8_verdicts.csv and prints the verdict rows.
"""
import json, os, re, sys
from pathlib import Path
E0 = "/home/ubuntu/e0-wt/e0"; sys.path.insert(0, E0)
os.environ.setdefault("E0_LIB", "libe0_v3.so")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from chemmanifold.moe import raw_features, project_elements, CPUFastMoE
import foam
from fieldsets import HF, A22, W, RU, BAND_NAMES, band_of

COV = "/home/ubuntu/runs/covloop"; E8 = "/home/ubuntu/runs/e8"
SP = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "CH4", "CH3", "CO", "CO2", "CH2O", "CH3OH", "C2H2", "C2H4",
      "C2H6", "N2", "NO", "NO2", "N2O", "HCN"]
SL_REF = 0.356314
C_X = {"c0": 0.060, "c1": -0.279, "c2": -0.028, "c3": -0.078}       # E2f reference (LOG E8)
C_ENS_X = -0.045; C_DIST_MEAN = 2.84; C_SD = 0.144; C_MEANABS = 0.111
HOT = ["1400-1600", "1600-1800", "1800-2000"]


def read_flame(d):
    T = foam.read_scalar(f"{d}/T"); p = foam.read_scalar(f"{d}/p")
    Y = np.maximum(np.stack([foam.read_scalar(f"{d}/{s}", len(T)) for s in SP], 1), 0.0)
    rho = p / (RU * T * (Y / W).sum(1))
    return dict(T=T, Y=Y, rho=rho, dt=np.full(len(T), foam.deltaT(d)))


def bench_x(name):
    p = f"{E8}/bench/{name}_p10/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p)).get("S_L")
    return None if s is None else s / SL_REF - 1


def gate(name):
    p = f"{E8}/legs/caseB_e8_{name}_2ms/gate.txt"
    if not os.path.exists(p):
        return None, None
    m = re.search(r"max front shift ([\d.]+) mm, final HRR ratio ([\d.]+)", open(p).read())
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results" / "e8"); out.mkdir(parents=True, exist_ok=True)
    runs = [f"e{i}" for i in range(4)]
    # ---- training set of e_i (rebuilt exactly as 27_train_moe: D6 (0 general + all seeded), drop 300k rng 0, + e8)
    D = {k: [] for k in ("T", "Y")}
    for it in (1, 2, 3, 4, 6):
        d = np.load(f"{COV}/iter{it}/pairs_seeded.npz", allow_pickle=True)
        for k in D:
            D[k].append(d[k])
    D = {k: np.concatenate(v) for k, v in D.items()}
    n0 = len(D["T"]); keep = np.sort(np.random.default_rng(0).choice(n0, n0 - 300000, replace=False))
    e8 = np.load(f"{E8}/pairs_e8.npz", allow_pickle=True)
    D = {k: np.concatenate([D[k][keep], e8[k]]) for k in D}
    sel = np.sort(np.random.default_rng(0).choice(len(D["T"]), 200000, replace=False))
    a0 = np.load("/home/ubuntu/runs/e2/models/r0/moe.npz")
    f = lambda T, Y: (raw_features(T, Y) - a0["x_mu"]) / a0["x_sd"]
    tree = cKDTree(f(D["T"][sel], D["Y"][sel]))
    M, rows = {}, []
    for name in runs + ["e0123"]:
        d = f"{E8}/bench/{name}_p10/0.01"
        dist = None
        if os.path.isdir(d):
            s = read_flame(d); m = (s["T"] >= 1400) & (s["T"] < 2400)
            dist = float(np.median(tree.query(f(s["T"][m], s["Y"][m]))[0]))
        sh, hr = gate(name)
        rows.append({"model": name, "x": bench_x(name), "own_flame_dNN_1400_2400": dist, "caseB_shift_mm": sh,
                     "caseB_hrr": hr, "caseB_fail": None if sh is None else bool(sh > 1.0 or hr < 0.5)})
    L = pd.DataFrame(rows)
    # ---- one-step band HRR bias on the ARC22 bench flame: e_i vs paired c_i
    B = read_flame("/home/ubuntu/runs/h9/arc22_p10_ref/0.01")
    c = np.load("/home/ubuntu/runs/h9/arc22_p10_ref/h9_arc_onestep_0.01.npz")
    ok = (c["rc"] == 0) & np.all(np.isfinite(c["Yo"]), 1)
    Qa = -(np.where(ok[:, None], (c["Yo"] - B["Y"]) / B["dt"][:, None], 0.0) * HF).sum(1)
    b = band_of(B["T"]); brow = []
    for name, md in [(f"e{i}", f"{E8}/models/e{i}") for i in range(4)] + [(f"c{i}", f"/home/ubuntu/runs/e2f/models/c{i}") for i in range(4)]:
        if not os.path.exists(f"{md}/moe.npz"):
            continue
        m = CPUFastMoE.load(f"{md}/moe.npz"); act = B["T"] >= m.T_frozen
        Rp = np.zeros_like(B["Y"])
        R, _ = m.rate(B["T"][act], B["Y"][act], B["dt"][act])
        Yn = project_elements(B["Y"][act], B["Y"][act] + B["dt"][act, None] * R, A22)
        Rp[act] = (Yn - B["Y"][act]) / B["dt"][act, None]
        Qm = -(Rp * HF).sum(1)
        r = {"model": name}
        for k, bn in enumerate(BAND_NAMES):
            sb = (b == k) & ok
            if sb.any() and (Qa[sb] * B["rho"][sb]).sum() != 0:
                r[bn] = (Qm[sb] * B["rho"][sb]).sum() / (Qa[sb] * B["rho"][sb]).sum() - 1
        brow.append(r)
    Bd = pd.DataFrame(brow).set_index("model")
    Bd.to_csv(out / "e8_bands.csv")
    # ---- metrics
    xs = L.set_index("model")["x"]; ds = L.set_index("model")["own_flame_dNN_1400_2400"]
    ex = [xs.get(r) for r in runs]; ed = [ds.get(r) for r in runs]
    if all(v is not None and not pd.isna(v) for v in ed):
        M["dist_mean"] = float(np.mean(ed))
    if all(v is not None and not pd.isna(v) for v in ex):
        M["x_sd"] = float(np.std(ex, ddof=1)); M["x_meanabs"] = float(np.mean(np.abs(ex))); M["x_mean"] = float(np.mean(ex))
    if xs.get("e0123") is not None and not pd.isna(xs.get("e0123")):
        M["ens_x"] = float(xs["e0123"])
    worse = {}
    for i in range(4):
        e, cc = f"e{i}", f"c{i}"
        if e in Bd.index and cc in Bd.index:
            for bn in HOT:
                M[f"beta_{e}_{bn}"] = float(Bd.loc[e, bn]); M[f"beta_{cc}_{bn}"] = float(Bd.loc[cc, bn])
                worse[(i, bn)] = (abs(Bd.loc[e, bn]) - abs(Bd.loc[cc, bn])) * 100
                M[f"worse_pp_pair{i}_{bn}"] = float(worse[(i, bn)])
    # Spearman over r0..r7, c0..c3, e0..e3
    rx = pd.read_csv(ROOT / "results/e2/models.csv").set_index("name")["x"]
    rd_ = pd.read_csv("/home/ubuntu/runs/e2/diag/d3b_ood_features.csv").set_index("set")["d_med"]
    cd_ = pd.read_csv(ROOT / "results/e2f/flame_distance.csv", index_col=0)["dNN_1400_2400"]
    pts = [(rd_[f"r{i}"], abs(rx[f"r{i}"])) for i in range(8)] + [(cd_[f"c{i}"], abs(C_X[f"c{i}"])) for i in range(4)]
    pts += [(ds[r], abs(xs[r])) for r in runs if ds.get(r) is not None and xs.get(r) is not None and not pd.isna(ds.get(r))]
    if len(pts) >= 12:
        rho_, p_ = spearmanr([p[0] for p in pts], [p[1] for p in pts])
        M["spearman_dist_absx"] = float(rho_); M["spearman_p"] = float(p_); M["spearman_n"] = len(pts)
    g = M.get
    V = []
    d = g("dist_mean")
    V.append(("E8-a", "pending" if d is None else ("refuted" if d >= 2.27 else ("supported" if d <= 1.4 else "not supported")),
              f"own-flame dNN mean over e0..e3 {d and round(d, 3)} (E2f 2.84; target <= 1.4, refuted >= 2.27)"))
    s = g("x_sd")
    V.append(("E8-b", "pending" if s is None else ("refuted" if s >= 0.144 else ("supported" if s <= 0.07 else "not supported")),
              f"sd x {s and round(s, 3)} (E2f 0.144)"))
    ma, ens = g("x_meanabs"), g("ens_x")
    if ma is None:
        v = "pending"
    elif ma >= 0.15:
        v = "refuted"
    elif ens is None:
        v = "pending"
    else:
        v = "supported" if (ma < 0.111 and abs(ens) <= 0.045) else "not supported"
    V.append(("E8-c", v, f"mean |x| {ma and round(ma, 3)} (E2f 0.111), ensemble x {ens and round(ens, 3)} (E2f -0.045)"))
    if len(worse) == 12:
        nbad = sum(1 for i in range(4) if any(worse[(i, bn)] > 4 for bn in HOT))
        okd = all(w <= 2 for w in worse.values())
        v = "refuted" if nbad >= 2 else ("supported" if okd else "not supported")
        V.append(("E8-d", v, f"max |beta_e| - |beta_c| over 1400-2000 K bands {round(max(worse.values()), 2)} pp; runs > 4 pp worse: {nbad}"))
    else:
        V.append(("E8-d", "pending", ""))
    legs = L[["model", "caseB_shift_mm", "caseB_hrr", "caseB_fail"]].to_dict("records")
    V.append(("E8-e", "reported", "legs " + "; ".join(f"{r['model']} {r['caseB_shift_mm']} mm / {r['caseB_hrr']}" for r in legs)
              + f"; Spearman(dNN, |x|) {g('spearman_dist_absx') and round(g('spearman_dist_absx'), 2)} (n {g('spearman_n')}, p {g('spearman_p') and round(g('spearman_p'), 3)})"))
    L.to_csv(out / "e8_models.csv", index=False)
    json.dump(M, open(out / "e8_metrics.json", "w"), indent=1)
    with open(out / "e8_verdicts.csv", "w") as fh:
        fh.write("id,verdict,numbers\n")
        for r in V:
            fh.write(f"{r[0]},{r[1]},\"{r[2]}\"\n")
    print(L.to_string()); print(Bd.round(4).to_string())
    for r in V:
        print(f"| {r[0]} | {r[1]} | {r[2]} |")


if __name__ == "__main__":
    main()
