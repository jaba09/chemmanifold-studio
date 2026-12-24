#!/usr/bin/env python3
"""ANNBENCH S10 sweep selection (LOG "ANNBENCH S10"): per family, the configuration with the lowest best validation loss
(bench.json history.best_val); ties within 0.5 % (of |best|) go to the smaller width, then to lr 1e-3. latent_eh / resfilm_eh take
the latent / resfilm choice.

  python scripts/56_s10_select.py SWEEP_DIR OUT.json      (SWEEP_DIR/<family>_lr<lr>_w<width>/bench.json)
"""
import glob, json, os, sys

sweep, out = sys.argv[1], sys.argv[2]
only_lr = float(sys.argv[3]) if len(sys.argv) > 3 else None   # S10 amendment: restrict to one lr (1e-3)
rows = {}
for f in sorted(glob.glob(os.path.join(sweep, "*", "bench.json"))):
    name = os.path.basename(os.path.dirname(f))
    fam, lr, w = name.rsplit("_", 2)
    d = json.load(open(f))
    h = d.get("history", {})
    if only_lr is not None and abs(float(lr[2:]) - only_lr) > 1e-12:
        continue
    rows.setdefault(fam, []).append({"name": name, "lr": float(lr[2:]), "width": float(w[1:]),
                                     "best_val": float(h.get("best_val", float("inf"))),
                                     "best_epoch": h.get("best_epoch"), "last_epoch": h.get("last_epoch"),
                                     "train_min": round(h.get("train_s", 0) / 60, 1), "n_params": d.get("n_params")})
chosen = {}
for fam, rs in rows.items():
    vmin = min(r["best_val"] for r in rs)
    # within 0.5 % of the best; |vmin| because the hetero loss (Gaussian NLL) is negative
    tied = [r for r in rs if r["best_val"] <= vmin + 0.005 * abs(vmin)]
    tied.sort(key=lambda r: (r["width"], abs(r["lr"] - 1e-3), r["best_val"]))
    chosen[fam] = {"lr": tied[0]["lr"], "width": tied[0]["width"], "best_val": tied[0]["best_val"],
                   "run": tied[0]["name"]}
for base, eh in (("latent", "latent_eh"), ("resfilm", "resfilm_eh")):
    if base in chosen:
        chosen[eh] = dict(chosen[base], from_family=base)
json.dump({"chosen": chosen, "runs": rows}, open(out, "w"), indent=1)
for fam, c in chosen.items():
    print(fam, c)
for fam, rs in rows.items():
    for r in sorted(rs, key=lambda r: r["best_val"]):
        print(f"  {r['name']:28s} best_val {r['best_val']:.4g} epoch {r['best_epoch']}/{r['last_epoch']} "
              f"{r['train_min']} min {r['n_params']} params")
