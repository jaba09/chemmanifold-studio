#!/usr/bin/env python3
"""COVLOOP: train the top-2 MoE (dt in, dY out, CPU) on physics-exploration pairs and export it.

  python scripts/27_train_moe.py OUT_DIR pairs.npz [more_pairs.npz ...] [--segments segments.npz ...]
         [--seed 0] [--threads 8] [--smoke] [--no-rollout]
Writes OUT_DIR/moe.npz (+ .json), OUT_DIR/chemmanifold_model.txt (C core, arch moe_top2) and
OUT_DIR/chemmanifold_tests.txt (selftest vectors, scripts/29).
Refuses any pairs file whose `origin` says CFD/DI (javier-methodology): starting states from CFD are flagged
`excluded` by step 4 and never reach this script.
"""
import argparse, os, subprocess, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from chemmanifold.moe import MoEConfig, MoESurrogate, RolloutThermo, write_core_model

SKEL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "mechanisms", "arc_gri30_nox22",
                    "gri30_skel43.yaml")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("pairs", nargs="+")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--experts", type=int, default=6)
    ap.add_argument("--dt-min", type=float, default=1e-6)
    ap.add_argument("--dt-max", type=float, default=1e-3)
    ap.add_argument("--segments", nargs="*", default=[], help="reference segments for the rollout loss")
    ap.add_argument("--no-rollout", action="store_true")
    ap.add_argument("--w-rollout", type=float, help="rollout loss weight (default MoEConfig.w_rollout)")
    ap.add_argument("--rollout-every", type=int, help="one rollout mini-batch every n joint batches")
    ap.add_argument("--epochs-joint", type=int)
    ap.add_argument("--epochs-expert", type=int)
    ap.add_argument("--w-rate", type=float)
    ap.add_argument("--w-state", type=float)
    ap.add_argument("--state-floor", type=float)
    ap.add_argument("--state-mode", choices=["abs", "rel"])
    ap.add_argument("--long-segments", nargs="*", default=[], help="long segments (scripts/31) for the long rollout loss")
    ap.add_argument("--w-long", type=float)
    ap.add_argument("--long-every", type=int)
    ap.add_argument("--rel-eps", type=float)
    ap.add_argument("--family-repeat", default="",
                    help="FAM:k,... repeat the pairs of these sampling families k times (e.g. F1:5,F2:5); "
                         "applied after --subset")
    ap.add_argument("--w-hrr", type=float, help="one-step heat-release loss weight (needs --mech thermo)")
    ap.add_argument("--hrr-eps", type=float)
    ap.add_argument("--hrr-tail", type=float)
    ap.add_argument("--w-nox", type=float, help="one-step NOx-increment loss weight (pairs with T > --nox-tmin)")
    ap.add_argument("--nox-tmin", type=float)
    ap.add_argument("--nox-eps", type=float)
    ap.add_argument("--proj-loss", action="store_true", help="losses on the element-projected increment")
    ap.add_argument("--w-elem", type=float, help="raw-increment element-imbalance penalty weight")
    ap.add_argument("--w-relinc", type=float, help="E6b relative increment loss weight (on --loss-species)")
    ap.add_argument("--relinc-eps", type=float, help="eps_s = relinc_eps x median |dY_s| (default 1e-3)")
    ap.add_argument("--band-balance", action="store_true", help="E6b: equal total weight per T band in the relinc loss")
    ap.add_argument("--w-local", type=float, help="expert-local standardised rate loss weight (default 0.25)")
    ap.add_argument("--loss-species", default="",
                    help="comma list: losses only on these species (E6 N-species override model); default all")
    ap.add_argument("--drop", type=int, default=0,
                    help="E8: after --subset, remove this many random pairs (rng --drop-seed) before --add")
    ap.add_argument("--drop-seed", type=int, default=0)
    ap.add_argument("--add", nargs="*", default=[], help="E8: pairs files appended after --drop (kept whole)")
    ap.add_argument("--subset", type=int, help="train on a random subset of this many pairs (ablations)")
    ap.add_argument("--subset-from-first", action="store_true",
                    help="draw --subset only from the FIRST pairs file and keep every pair of the others (seeded data)")
    ap.add_argument("--mech", default=SKEL, help="thermo source for the rollout T inversion")
    ap.add_argument("--smoke", action="store_true", help="tiny network and epochs (pipeline test only)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    D = {k: [] for k in ("T", "Y", "dt", "dY", "family")}
    species = None
    for p in a.pairs:
        d = np.load(p, allow_pickle=True)
        if "origin" in d and any(str(o).lower() in ("cfd", "di", "shadow") for o in np.unique(d["origin"])):
            sys.exit(f"{p}: contains CFD/DI pairs; COVLOOP trains on physics exploration only")
        keep = ~d["excluded"] if "excluded" in d else np.ones(len(d["T"]), bool)
        sp = [str(s) for s in d["species"]]
        if species is None:
            species = sp
        elif sp != species:
            sys.exit(f"{p}: species order differs")
        for k in D:
            if k == "family":
                D[k].append(np.asarray(d["family"]).astype(str)[keep] if "family" in d else
                            np.full(int(keep.sum()), "seeded"))
            else:
                D[k].append(d[k][keep])
    n_first = len(D["T"][0])
    D = {k: np.concatenate(v) for k, v in D.items()}
    cfg = MoEConfig(n_experts=a.experts, seed=a.seed, threads=a.threads, species=species,
                    dt_min=a.dt_min, dt_max=a.dt_max)
    if a.smoke:
        cfg.expert_hidden, cfg.router_hidden = 32, 16
        cfg.epochs_router, cfg.epochs_expert, cfg.epochs_joint = 3, 5, 5
    if a.w_rollout is not None:
        cfg.w_rollout = a.w_rollout
    if a.rollout_every is not None:
        cfg.rollout_every = a.rollout_every
    for k in ("epochs_joint", "epochs_expert", "w_rate", "w_state", "state_floor", "state_mode", "rel_eps", "w_long", "long_every", "w_hrr", "hrr_eps", "hrr_tail", "w_elem", "w_nox", "nox_tmin", "nox_eps", "w_relinc", "relinc_eps", "w_local"):
        if getattr(a, k) is not None:
            setattr(cfg, k, getattr(a, k))
    if a.proj_loss:
        cfg.proj_loss = True
    if a.band_balance:
        cfg.band_balance = True
    if a.loss_species:
        cfg.loss_species = [x for x in a.loss_species.split(",") if x]
        bad = [x for x in cfg.loss_species if x not in species]
        if bad:
            sys.exit(f"--loss-species: {bad} not in the pairs' species")
    if a.subset and a.subset_from_first:
        rest = np.arange(n_first, len(D["T"]))
        sel = np.concatenate([np.random.default_rng(a.seed).choice(n_first, max(0, min(n_first, a.subset - len(rest))),
                                                                   replace=False), rest])
        print(f"subset: {len(sel) - len(rest)} pairs from {a.pairs[0]} + all {len(rest)} from the other files")
        D = {k: v[sel] for k, v in D.items()}
    elif a.subset and a.subset < len(D["T"]):
        sel = np.random.default_rng(a.seed).choice(len(D["T"]), a.subset, replace=False)
        D = {k: v[sel] for k, v in D.items()}
    if a.drop:
        n0 = len(D["T"])
        keep = np.sort(np.random.default_rng(a.drop_seed).choice(n0, n0 - a.drop, replace=False))
        D = {k: v[keep] for k, v in D.items()}
        print(f"drop: removed {a.drop} of {n0} pairs (rng {a.drop_seed})")
    for p in a.add:
        d = np.load(p, allow_pickle=True)
        if "origin" in d and any(str(o).lower() in ("cfd", "di", "shadow") for o in np.unique(d["origin"])):
            sys.exit(f"{p}: contains CFD/DI pairs; COVLOOP trains on physics exploration only")
        if [str(x) for x in d["species"]] != species:
            sys.exit(f"{p}: species order differs")
        keep = ~d["excluded"] if "excluded" in d else np.ones(len(d["T"]), bool)
        for k in ("T", "Y", "dt", "dY"):
            D[k] = np.concatenate([D[k], d[k][keep]])
        D["family"] = np.concatenate([D["family"], np.asarray(d["family"]).astype(str)[keep] if "family" in d
                                      else np.full(int(keep.sum()), "added")])
        print(f"add: {int(keep.sum())} pairs from {p} -> {len(D['T'])}")
    if a.family_repeat:
        idx = [np.arange(len(D["T"]))]
        for tok in a.family_repeat.split(","):
            f, k = tok.split(":")
            m = np.where(D["family"] == f)[0]
            idx += [m] * (int(k) - 1)
            print(f"family {f}: {len(m)} pairs x {k}")
        idx = np.concatenate(idx)
        D = {k: v[idx] for k, v in D.items()}
    D.pop("family")
    seg = None
    if a.segments and not a.no_rollout:
        parts = [np.load(p, allow_pickle=True) for p in a.segments]
        for p, d in zip(a.segments, parts):
            if [str(x) for x in d["species"]] != species:
                sys.exit(f"{p}: species order differs")
        seg = {k: np.concatenate([d[k] for d in parts]) for k in ("T0", "Y0", "dt", "Tref", "Yref")}
    else:
        cfg.w_rollout = 0.0
    lseg = None
    if a.long_segments:
        parts = [np.load(p, allow_pickle=True) for p in a.long_segments]
        for p, d in zip(a.long_segments, parts):
            if [str(x) for x in d["species"]] != species:
                sys.exit(f"{p}: species order differs")
        lseg = {k: np.concatenate([d[k] for d in parts]) for k in ("T0", "Y0", "dt", "Tref", "Yref")}
    th = RolloutThermo(species, a.mech) if (seg is not None or lseg is not None or (a.w_hrr or 0) > 0 or a.proj_loss or (a.w_elem or 0) > 0) else None
    t0 = time.time()
    log = open(os.path.join(a.out, "train.log"), "w")
    m = MoESurrogate(cfg).fit(D["T"], D["Y"], D["dt"], D["dY"],
                              log=lambda s: (s := time.strftime("%H:%M:%S ") + s, print(s, flush=True), log.write(s + "\n"),
                                             log.flush()),
                              segments=seg, thermo=th, long_segments=lseg)
    m.history["train_s"] = time.time() - t0
    m.history["n_pairs"] = int(len(D["T"]))
    m.save(os.path.join(a.out, "moe.npz"))
    write_core_model(os.path.join(a.out, "chemmanifold_model.txt"), m.arrays, species)
    print(f"trained on {len(D['T'])} pairs in {m.history['train_s']:.0f} s -> {a.out}")
    # selftest vectors for the plug-in / UDF (chemmanifold_tests.txt), checked against numpy
    subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "29_export_moe_tests.py"), a.out, a.pairs[0]], check=not cfg.loss_species)
    # (an N-species override model's untrained outputs make its full-state step meaningless, so its full-state
    #  selftest may fail; its parity is checked on the override path by scripts/44_e6_nox.py parity)


if __name__ == "__main__":
    main()
