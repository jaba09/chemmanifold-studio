#!/usr/bin/env python3
"""Figures of the ANN-benchmark paper from results/annbench (run from this folder):
    python make_figs.py ../../results/annbench figs
CFD numbers (S4) are copied from results/annbench/s4/summary.md (no machine-readable file exists)."""
import csv, sys, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
C = {"resfilm": "#257de0", "moe": "#f47230", "latent": "#00b894", "grey": "#8a8a8a", "ink": "#222222"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#888888", "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
NAMES = {"latent": "latent ODE", "resfilm": "ResNet-FiLM", "node": "neural ODE", "deeponet": "DeepONet",
         "hetero": "heterosc. MLP", "moe": "MoE (ref.)", "pgmoe": "phys.-gated MoE", "mlp": "MLP (rate)",
         "fourier": "Fourier MLP", "mlp_state": "MLP (state)", "kan": "KAN", "mlp_dy": "MLP (dY)",
         "transformer": "transformer", "wide": "wide MLP"}

# Fig 1: S1 screen, accuracy vs cost
rows = [r for r in csv.DictReader(open(os.path.join(src, "s1", "scores_s1.csv"))) if not r["model"].startswith("gbt")]
OFF = {"mlp_dy": (-5, 4, "right"), "fourier": (-5, 0, "right"), "mlp": (-6, -1, "right"),
       "mlp_state": (-6, -6, "right"), "hetero": (-4, -13, "center"), "deeponet": (0, 6, "center"),
       "pgmoe": (5, -9, "left")}
sel = {"latent", "resfilm", "node", "deeponet", "hetero", "moe"}
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for r in rows:
    m = r["model"].split("_s1")[0] if "_s1" in r["model"] else r["model"]
    x, y = float(r["us_per_state"]), float(r["nrmse_all"])
    s = m in sel
    ax.scatter(x, y, s=30, color=C["resfilm"] if s else "white", edgecolor=C["resfilm"] if s else C["grey"],
               linewidth=1.2, zorder=3)
    dx, dy, ha = OFF.get(m, (5, 3, "left"))
    ax.annotate(NAMES.get(m, m), (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7, ha=ha,
                color=C["ink"] if s else "#666666")
ax.set_xscale("log")
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter
ax.xaxis.set_major_locator(FixedLocator([10, 20, 50, 100, 200]))
ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
ax.set_xlim(10, 400)
ax.set_xlabel(r"inference cost ($\mu$s per state, 1 thread)")
ax.set_ylabel("held-out increment NRMSE (all species)")
ax.set_title("S1 screen (single models, 400k pairs): filled = sent to S3", fontsize=8, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_s1_screen.pdf")); plt.close(fig)

# Fig 2: 1D bench S_L error (S4)
phi = [0.7, 1.0, 1.3]
err = {"resfilm": [12.6, -11.6, -2.0], "moe": [-9.5, -12.9, 9.7]}
fig, ax = plt.subplots(figsize=(4.6, 3.0))
w = 0.34
for i, k in enumerate(["resfilm", "moe"]):
    xs = [j + (i - 0.5) * w for j in range(3)]
    ax.bar(xs, err[k], width=w - 0.03, color=C[k], label=NAMES[k] + " ensemble", zorder=3)
ax.axhline(0, color=C["ink"], linewidth=0.8)
ax.set_xticks(range(3)); ax.set_xticklabels([rf"$\phi$ = {p}" for p in phi])
ax.set_ylabel(r"$S_L$ error vs ARC22 (%)")
ax.text(1, -30, "latent ODE: -84 % at $\\phi$ = 1.0,\nflame not held at 0.7 and 1.3", ha="center", fontsize=7,
        color="#555555")
ax.set_ylim(-36, 18)
ax.legend(frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_bench_sl.pdf")); plt.close(fig)

# Fig 3: offline rank vs CFD rank (slope chart)
off = {"latent": 1, "resfilm": 2, "moe": 3}            # order of S3 mean rank 1.25 / 2.5 / 4.5 among the three
cfd = {"resfilm": 1, "moe": 2, "latent": 3}            # Case B HRR ratio 0.92 / 0.86 / 0.29 and bench |S_L| error
fig, ax = plt.subplots(figsize=(3.6, 3.0))
for k in off:
    ax.plot([0, 1], [off[k], cfd[k]], color=C[k], linewidth=2, marker="o", markersize=8, zorder=3)
    ax.annotate(NAMES[k], (1, cfd[k]), xytext=(8, -3), textcoords="offset points", fontsize=8)
ax.set_xticks([0, 1]); ax.set_xticklabels(["offline (S3)", "CFD (S4)"])
ax.set_yticks([1, 2, 3]); ax.invert_yaxis(); ax.set_ylabel("rank among the three ensembles")
ax.set_xlim(-0.2, 1.8); ax.grid(False)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_rank_flip.pdf")); plt.close(fig)
print("ok")
