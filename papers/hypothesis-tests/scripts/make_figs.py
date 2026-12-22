"""Figures for the hypothesis-tests paper. Numbers are copied from results/e2, e2f, e8, e10, e10b, e11, e11b, e12
and results/annbench/s5 (branch claude/project-thread-1fegxx) as cited in the text; run: python scripts/make_figs.py"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Fig 1: single-run bench error x = S_L/S_L,ARC22 - 1 by recipe; ensemble (4 members, E2: 8) as a diamond
singles = {
    "E2 (D6, 20 ep.)":       ([-0.190, -0.172, 0.028, -0.370, -0.727, -0.424, -0.263, 0.297], -0.096),
    "E2f (60 ep.)":          ([0.060, -0.279, -0.028, -0.078], -0.045),
    "E8 (+drift data)":      ([-0.118, -0.755, -0.176, -0.114], -0.026),
    "E10 (Case A swap)":     ([-0.126, -0.307, -0.102, -0.166], -0.133),
    "E10b (Case A added)":   ([-0.317, -0.403, -0.081, -0.160], -0.200),
    "E12 (rollout x50)":     ([-0.148, -0.323, -0.240, -0.153], -0.176),
    "ResNet-FiLM (S3)":      ([-0.100, -0.105, -0.118, -0.238], None),
}
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for i, (k, (xs, ens)) in enumerate(singles.items()):
    ax.scatter([i] * len(xs), xs, s=22, color="0.35", zorder=3, label="single run" if i == 0 else None)
    if ens is not None:
        ax.scatter([i + 0.18], [ens], marker="D", s=40, color="#c0392b", zorder=4,
                   label="ensemble" if i == 0 else None)
ax.axhline(0, color="k", lw=0.8)
ax.axhspan(-0.10, 0.10, color="0.9", zorder=0)
ax.set_xticks(range(len(singles)))
ax.set_xticklabels(list(singles), rotation=30, ha="right", fontsize=8)
ax.set_ylabel(r"bench error $x = S_L/S_{L,\mathrm{ARC22}} - 1$")
ax.legend(fontsize=8, loc="upper right", frameon=False)
fig.tight_layout()
fig.savefig("figs/fig_scatter.pdf")

# Fig 2: Case A hot |dT| at 25 ms vs Case B front shift at 10 ms (ensembles)
pts = [  # label, case B shift mm, case A |dT| K, marker
    ("E2 BASE", 0.55, 23.2, "o", (-10, -12)), ("E9 = E2f", 0.05, 32.8, "o", (5, 3)), ("E10", 2.85, 755.9, "o", (5, 3)),
    ("E10b", 0.55, 455.6, "o", (5, 3)), ("ResNet-FiLM", 0.65, 26.3, "s", (4, 6)), ("M4a", 1.20, 24.4, "^", (5, 3)),
    ("M4b", 0.30, 26.0, "^", (-14, 6)), ("M8", 0.45, 24.8, "^", (-16, 5)), ("E12", 0.65, 21.7, "o", (5, -9)),
    ("ablation-7 D6*", 0.25, 12.0, "x", (5, 3)),
]
fig, ax = plt.subplots(figsize=(5.2, 3.8))
for lab, b, a, m, off in pts:
    ax.scatter(b, a, marker=m, s=40, color="#c0392b" if m == "x" else "0.2", zorder=3)
    ax.annotate(lab, (b, a), textcoords="offset points", xytext=off, fontsize=7.5)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.03, 5); ax.set_ylim(8, 1500)
ax.axvline(0.55, color="0.6", ls="--", lw=0.8); ax.axhline(32.8, color="0.6", ls="--", lw=0.8)
ax.set_xlabel("Case B front shift after 10 ms [mm]")
ax.set_ylabel(r"Case A hot-zone $|\Delta T|$ after 25 ms [K]")
fig.tight_layout()
fig.savefig("figs/fig_tradeoff.pdf")
