"""Fig. s10: offline mean-rank position vs flow rank for the S10 flow set.
Values from results/annbench/s10/summary.md (Tables 2 and 3 there)."""
import sys, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out = sys.argv[1] if len(sys.argv) > 1 else "figs"
# name, offline position (by mean rank), flow rank, passes flow gate
D = [("DeepONet", 5, 1, True), ("ResNet-FiLM eh", 1, 2, True), ("latent ODE eh", 6, 3, True),
     ("ResNet-FiLM", 2, 4, True), ("MoE", 7, 5, True), ("latent ODE", 3, 6, False),
     ("heterosc. MLP", 4, 7, False)]
fig, ax = plt.subplots(figsize=(3.6, 3.4))
ax.plot([0.5, 7.5], [0.5, 7.5], ls="--", lw=1, color="0.6", zorder=0)
for n, x, y, ok in D:
    ax.scatter(x, y, s=48, color="#2a6fb0", facecolor="#2a6fb0" if ok else "white", lw=1.5, zorder=3)
    ax.annotate(n, (x, y), xytext=(6, -3), textcoords="offset points", fontsize=7.5, color="0.15")
ax.set_xlim(0.5, 8.9); ax.set_ylim(7.5, 0.5)
ax.set_xticks(range(1, 8)); ax.set_yticks(range(1, 8))
ax.set_xlabel("offline position (mean rank)"); ax.set_ylabel("flow rank")
ax.text(0.97, 0.97, r"Spearman $\rho=0.07$, $n=7$", transform=ax.transAxes, ha="right", va="top", fontsize=8)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(color="0.92", lw=0.6); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig(f"{out}/fig_s10_rank.pdf"); fig.savefig(f"/tmp/fig_s10_rank.png", dpi=150)
