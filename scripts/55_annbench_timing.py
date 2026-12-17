#!/usr/bin/env python3
"""ANNBENCH timing check: us_per_state exactly as scripts/52 (1 thread, first <= 4096 active pairs (T >= 450 K) of the
held-out file, one warm-up call, then 3 timed calls of model.rate), repeated R times -> median / min / max.
For COVLOOP MoE models (numpy CPUFastMoE) also counts, on the same batch: top-1 split sizes per expert, boundary states
(w2 > 0, evaluated by two experts) and the per-state Python expert calls of the inter-expert discrepancy, and times the
rate call split into gate + experts vs the discrepancy loop.

  python scripts/55_annbench_timing.py HELDOUT.npz --models NAME=DIR[,DIR...] ... --reps 5 --out timing.json
"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import torch


class Ens:
    def __init__(self, ms):
        self.m = ms

    def rate(self, T, Y, dt):
        return np.mean([x.rate(T, Y, dt) for x in self.m], 0)


def time_rate(model, T, Y, dt, reps):
    out = []
    for _ in range(reps):
        model.rate(T, Y, dt)
        t0 = time.perf_counter()
        for _ in range(3):
            model.rate(T, Y, dt)
        out.append((time.perf_counter() - t0) / (3 * len(T)) * 1e6)
    return out


def moe_counts(f, T, Y, dt):
    R, info = f.rate(T, Y, dt)
    k1, w2 = info["k1"], info["w2"]
    b = w2 > 0
    return {"K": int(f.K), "n_states": int(len(T)), "top1_split": np.bincount(k1, minlength=f.K).tolist(),
            "n_boundary": int(b.sum()), "boundary_share": float(b.mean()),
            "expert_batch_calls": int(len(np.unique(k1)) + len(np.unique(info["k2"][b]))),
            "disc_single_state_expert_calls": int(b.sum()), "tau_gate": float(f.tau)}


def moe_split_time(f, T, Y, dt, reps):
    """time of one rate call without the per-state discrepancy loop (gate + batched experts + PCA) vs full."""
    full, nodisc = [], []
    orig = f._expert
    for _ in range(reps):
        t0 = time.perf_counter(); f.rate(T, Y, dt); full.append(time.perf_counter() - t0)
        calls = {"n": 0}

        def ex(k, xs, ls, _o=orig, _c=calls):
            if len(xs) == 1:
                _c["n"] += 1
                return np.zeros((1, f.a[f"e0_b{f.nl - 1}"].shape[0]))
            return _o(k, xs, ls)
        f._expert = ex
        t0 = time.perf_counter(); f.rate(T, Y, dt); nodisc.append(time.perf_counter() - t0)
        f._expert = orig
    n = len(T)
    return {"us_full": float(np.median(full) / n * 1e6), "us_without_disc_loop": float(np.median(nodisc) / n * 1e6)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("heldout")
    ap.add_argument("--models", nargs="+", required=True)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    torch.set_num_threads(1)
    from chemmanifold import annbench as ab
    H = dict(np.load(a.heldout, allow_pickle=True))
    T, Y, dt = H["T"], H["Y"], H["dt"]
    i = np.where(T >= 450.0)[0][:min(4096, len(T))]
    T, Y, dt = T[i], Y[i], dt[i]
    res = {}
    for spec in a.models:
        name, dirs = spec.split("=")
        ms = [ab.load_any(d) for d in dirs.split(",")]
        model = ms[0] if len(ms) == 1 else Ens(ms)
        t = time_rate(model, T, Y, dt, a.reps)
        r = {"dirs": dirs, "us_per_state_runs": t, "median": float(np.median(t)), "min": float(min(t)),
             "max": float(max(t))}
        if len(ms) == 1 and isinstance(ms[0], ab.MoEAdapter):
            r["path"] = "numpy CPUFastMoE (moe.npz)"
            r.update(moe_counts(ms[0].f, T, Y, dt))
            r.update(moe_split_time(ms[0].f, T, Y, dt, a.reps))
        elif len(ms) == 1:
            r["path"] = type(ms[0]).__name__
        res[name] = r
        print(name, json.dumps({k: v for k, v in r.items() if k not in ("dirs", "us_per_state_runs")}), flush=True)
    json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
