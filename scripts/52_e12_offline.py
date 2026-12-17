#!/usr/bin/env python3
"""E12-e offline losses (docs/experiments/LOG.md section "E12 stronger chained-step (rollout) training").
Read-only on the models. For each model dir (E2f c0..c3 and E12 d0..d3, paired by seed):

  python scripts/52_e12_offline.py OUT.csv NAME=MODEL_DIR:SEED [NAME=MODEL_DIR:SEED ...]

- held-out one-step loss: pairs of general/pairs.npz that the model's own --subset draw (rng(seed), as scripts/27
  --subset-from-first) left out, i.e. never trained on; paired c_i / d_i share the seed, hence the same held-out set.
  200k of them (rng(0)). With the D6 recipe (--subset 2184110 = all seeded pairs) the draw from pairs.npz is empty, so
  the whole of general/pairs.npz (1,102,546 general-sampling pairs) is held out for every model. One pure-surrogate step as the rollout loss does it (Y + dt R with R = 0 at T <= T_frozen,
  element projection, T from h at fixed h); loss = mean squared error of the standardised features (T, Box-Cox Y)
  against the ARC22 label (Y + dY, T from h). Also reported: |dT| mean and the rate-space error is not used, because
  its scaling (R_mu, R_sd) is folded into each model's last layer.
- 24-step rollout loss: the training loss (moe.py _RolloutLoss, mean over steps of the feature MSE) on
  (a) general/segments.npz, all 4000 (in-sample: the segments both recipes train on; must reproduce the trainer's
      "final rollout loss (all segments)", which checks this code),
  (b) general/long_segments.npz and (c) general/ign_segments.npz, first 24 steps (never used by either recipe);
  plus (b) over all 200 steps.
The thermo (NASA inversion, projection) is the trainer's RolloutThermo; the rate is the exported numpy model
(CPUFastMoE.rate), so the check (a) also covers the export.
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, torch
from chemmanifold.moe import CPUFastMoE, RolloutThermo, BC_FLOOR, BC_LAMBDA

torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "4")))
COV = "/home/ubuntu/runs/covloop"
FIRST = f"{COV}/general/pairs.npz"
OTHERS = [f"{COV}/iter{i}/pairs_seeded.npz" for i in (1, 2, 3, 4, 6)]
NS = 2184110
MECH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "mechanisms", "arc_gri30_nox22",
                    "gri30_skel43.yaml")   # = scripts/27 SKEL (the trainer's rollout thermo)


def feat(m, T, Y):
    bc = ((np.clip(Y, 0, None) + BC_FLOOR) ** BC_LAMBDA - 1.0) / BC_LAMBDA
    return (np.concatenate([T[:, None], bc], 1) - m.a["x_mu"]) / m.a["x_sd"]


def step(m, th, T, Y, dt, h0, chunk=50000):
    Yn, Tn = np.empty_like(Y), np.empty_like(T)
    for s in range(0, len(T), chunk):
        sl = slice(s, s + chunk)
        R, _ = m.rate(T[sl], Y[sl], dt[sl])
        R = R * (T[sl] > m.T_frozen)[:, None]
        y = th.proj(torch.as_tensor(Y[sl]), torch.as_tensor(Y[sl] + dt[sl, None] * R))
        Tn[sl] = th.nasa(y, torch.as_tensor(h0[sl]), torch.as_tensor(T[sl])).numpy()
        Yn[sl] = y.numpy()
    return Tn, Yn


def rollout(m, th, seg, n):
    T, Y, dt = seg["T0"].astype(float), seg["Y0"].astype(float), seg["dt"].astype(float)
    h0 = th.nasa.enthalpy(torch.as_tensor(Y), torch.as_tensor(T)).numpy()
    loss = []
    for k in range(n):
        T, Y = step(m, th, T, Y, dt, h0)
        e = (feat(m, T, Y) - feat(m, seg["Tref"][:, k], seg["Yref"][:, k])) ** 2
        loss.append(np.nanmean(e))
    return float(np.mean(loss)), float(np.nanmean(np.abs(T - seg["Tref"][:, n - 1])))


def main():
    out, specs = sys.argv[1], sys.argv[2:]
    D = np.load(FIRST); n_first = len(D["T"])
    n_rest = sum(len(np.load(f)["T"]) for f in OTHERS)
    n_draw = max(0, min(n_first, NS - n_rest))
    species = [str(s) for s in D["species"]]
    th = RolloutThermo(species, MECH)
    segs = {k: dict(np.load(f"{COV}/general/{f}")) for k, f in
            (("train", "segments.npz"), ("long", "long_segments.npz"), ("ign", "ign_segments.npz"))}
    rows = []
    for sp in specs:
        name, rest = sp.split("=", 1); mdir, seed = rest.rsplit(":", 1); seed = int(seed)
        t0 = time.time()
        m = CPUFastMoE.load(f"{mdir}/moe.npz")
        drawn = np.random.default_rng(seed).choice(n_first, n_draw, replace=False)
        held = np.setdiff1d(np.arange(n_first), drawn)
        held = np.sort(np.random.default_rng(0).choice(held, min(200000, len(held)), replace=False))
        T, Y, dt, dY = D["T"][held].astype(float), D["Y"][held].astype(float), D["dt"][held].astype(float), D["dY"][held].astype(float)
        h0 = th.nasa.enthalpy(torch.as_tensor(Y), torch.as_tensor(T)).numpy()
        Yl = Y + dY
        Tl = th.nasa(torch.as_tensor(Yl), torch.as_tensor(h0), torch.as_tensor(T)).numpy()
        Tp, Yp = step(m, th, T, Y, dt, h0)
        one = float(np.nanmean((feat(m, Tp, Yp) - feat(m, Tl, Yl)) ** 2))
        hot = T >= 1400
        one_hot = float(np.nanmean((feat(m, Tp[hot], Yp[hot]) - feat(m, Tl[hot], Yl[hot])) ** 2))
        r = {"model": name, "seed": seed, "n_heldout_pool": n_first - n_draw, "n_onestep": len(held),
             "onestep_feat_mse": one, "onestep_feat_mse_T1400": one_hot, "onestep_absdT_K": float(np.nanmean(np.abs(Tp - Tl)))}
        r["roll24_train"], r["roll24_train_absdT_K"] = rollout(m, th, segs["train"], 24)
        r["roll24_long"], r["roll24_long_absdT_K"] = rollout(m, th, segs["long"], 24)
        r["roll24_ign"], r["roll24_ign_absdT_K"] = rollout(m, th, segs["ign"], 24)
        r["roll200_long"], r["roll200_long_absdT_K"] = rollout(m, th, segs["long"], 200)
        r["eval_s"] = round(time.time() - t0)
        print(r, flush=True); rows.append(r)
    import pandas as pd
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    main()
