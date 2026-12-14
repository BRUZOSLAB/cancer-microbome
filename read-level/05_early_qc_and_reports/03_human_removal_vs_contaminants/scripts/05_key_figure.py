#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 05_key_figure.py
# Purpose: Key figure: human-associated bacteria against the share of reads
#          removed as human, by quartile.
# Inputs:  tables/per_sample_human_removal_and_contaminants.tsv.
# Outputs: figures/KEY_human_bacteria_vs_human_removed.{png,pdf}.
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/03_human_removal_vs_contaminants/scripts/05_key_figure.py
# ------------------------------------------------------------------------------
"""Key figure: human-associated bacteria vs reads removed as human.
Run: see the header above."""
import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

OUT = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/human_removal_vs_contaminants")
SURFACE = "#fcfcfb"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUE = "#2a78d6"
plt.rcParams.update({"figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 12})

d = pd.read_csv(f"{OUT}/tables/per_sample_human_removal_and_contaminants.tsv", sep="\t")
d = d[d.bacterial_genus_pairs >= 100]
x, y = d.human_assoc_pct, d.human_pct_of_input

# equal-size quartiles of human-associated share (rank-based, so ties at 0% split evenly)
q = pd.qcut(x.rank(method="first"), 4, labels=False)
groups = [y[q == k].values for k in range(4)]
bounds = [(x[q == k].min(), x[q == k].max()) for k in range(4)]

# statistics: continuous rank correlation + equivalence (TOST, |rho| < 0.1) + group test
n = len(d)
rho, p = stats.spearmanr(x, y)
se = 1 / np.sqrt(n - 3)
z = np.arctanh(rho)
ci95 = np.tanh(z + np.array([-1.96, 1.96]) * se)
bound = 0.1
p_tost = max(1 - stats.norm.cdf((z + np.arctanh(bound)) / se), stats.norm.cdf((z - np.arctanh(bound)) / se))
kw_h, kw_p = stats.kruskal(*groups)
print(f"n={n} rho={rho:.3f} p={p:.3f} CI95={ci95.round(3)} TOST(|rho|<{bound}) p={p_tost:.3f} "
      f"Kruskal-Wallis H={kw_h:.2f} p={kw_p:.2f} medians={[round(float(np.median(g)), 3) for g in groups]}")

fig, ax = plt.subplots(figsize=(8, 5.6))
rng = np.random.default_rng(1)
for k, g in enumerate(groups):
    ax.scatter(k + rng.uniform(-0.22, 0.22, len(g)), g, s=14, color=BLUE, alpha=0.35, linewidths=0, zorder=2)
ax.boxplot(groups, positions=range(4), widths=0.55, whis=(5, 95), showfliers=False, patch_artist=True,
           boxprops=dict(facecolor="none", edgecolor=INK, linewidth=1.4),
           whiskerprops=dict(color=INK, linewidth=1.4), capprops=dict(color=INK, linewidth=1.4),
           medianprops=dict(color=INK, linewidth=3), zorder=3)

ax.set_yscale("log")
ax.set_ylim(0.00015, 200)
ax.set_yticks([0.001, 0.01, 0.1, 1, 10])
ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_yticklabels(["0.001%", "0.01%", "0.1%", "1%", "10%"])
ax.yaxis.grid(True, color=GRID, linewidth=0.6)
ax.set_axisbelow(True)
names = ["Low", "Medium", "High", "Very high"]
ax.set_xticks(range(4))
ax.set_xticklabels([f"{nm}\n{lo:.1f}–{hi:.1f}%" if hi < 50 else f"{nm}\n{lo:.1f}–{hi:.0f}%"
                    for nm, (lo, hi) in zip(names, bounds)])
ax.tick_params(axis="x", length=0)
ax.set_xlabel("Human-associated bacteria (skin, mouth, gut), % of bacterial reads", labelpad=10)
ax.set_ylabel("Reads removed as human")
ax.text(0.99, 0.985, f"Spearman ρ = {rho:+.2f}  (p = {p:.2f}),  n = {n}", transform=ax.transAxes,
        ha="right", va="top", fontsize=11, color=INK2)

fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/figures/KEY_human_bacteria_vs_human_removed.{ext}", dpi=300)
