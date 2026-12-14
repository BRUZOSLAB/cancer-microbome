#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_figures.py
# Purpose: Figures 0-5: distribution of human removal, its relation to
#          contaminant share by DNA prep and flowcell, partial residuals,
#          per-genus correlations, diagnostics.
# Inputs:  tables/.
# Outputs: figures/fig0-fig5 (.png).
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/03_human_removal_vs_contaminants/scripts/03_figures.py
# ------------------------------------------------------------------------------
"""Figures. Run: see the header above."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

OUT = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/human_removal_vs_contaminants")
# Palette: atlas/make_atlas.py (light mode)
SURFACE = "#fcfcfb"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7"]
OTHER = "#c3c2b7"
plt.rcParams.update({"figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold"})

d = pd.read_csv(f"{OUT}/tables/per_sample_human_removal_and_contaminants.tsv", sep="\t")
corr = pd.read_csv(f"{OUT}/tables/stats_correlations.tsv", sep="\t").set_index("outcome")
G = pd.read_csv(f"{OUT}/tables/per_genus_clr_correlations.tsv", sep="\t")
X = "human_pct_of_input"
d["wga"] = (d.dna_prep == "wga").astype(int)
d["bam"] = (d.source == "BAM").astype(int)
d["tissue"] = d.tissue_name.fillna("none")
fc_n = d.flowcell.value_counts()
d["batch"] = np.where(d.flowcell.map(fc_n) >= 5, d.flowcell, "other_small_fc")
d["log_depth"] = np.log10(d.human_in_pairs)
eps = d.loc[d[X] > 0, X].min() / 2
rel = d[d.bacterial_genus_pairs >= 100]
PK = "partial[depth+WGA+source+tissue+batch]"


def fmt_p(p):
    return "p < 0.0001" if p < 1e-4 else f"p = {p:.4f}" if p < 0.01 else f"p = {p:.2f}"


def annotate(ax, y):
    c = corr.loc[y]
    ax.text(0.02, 0.98, f"Spearman ρ = {c.spearman_rho:.2f} ({fmt_p(c.spearman_p)}), n = {int(c.n)}\n"
            f"adjusted ρ = {c[PK + '_r']:.2f} ({fmt_p(c[PK + '_p'])})",
            transform=ax.transAxes, va="top", ha="left", fontsize=8, color=INK2,
            bbox=dict(facecolor=SURFACE, edgecolor="none", alpha=0.85, pad=2))


def by_wga(ax, df, y, ylab, logy=False):
    for w, col, lab in [(0, SERIES[0], "native DNA"), (1, SERIES[1], "WGA")]:
        for b, mk in [(0, "o"), (1, "^")]:
            s = df[(df.wga == w) & (df.bam == b)]
            ax.scatter(s[X] + eps, s[y], s=16, marker=mk, color=col, alpha=0.6, linewidths=0.4,
                       edgecolors=SURFACE, label=f"{lab}, {'BAM' if b else 'FASTQ'} source")
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("symlog", linthresh=1)
        ax.set_ylim(bottom=0)
    ax.set_xlabel("reads removed as human (% of pairs entering human removal)")
    ax.set_ylabel(ylab)
    annotate(ax, y)


# ---------------------------------------------------------------- Fig 1: relative load by WGA
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
for ax, (y, lab, t) in zip(axes, [
        ("human_assoc_pct", "human-associated genera (% of bacterial genus reads)", "Human-associated bacteria"),
        ("reagent_pct", "reagent / kit genera (% of bacterial genus reads)", "Reagent (kitome) genera"),
        ("combined_pct", "all listed contaminants (% of bacterial genus reads)", "Combined contaminant load")]):
    by_wga(ax, rel, y, lab)
    ax.set_title(t, loc="left")
    ax.set_ylim(-3, 112)
axes[0].legend(loc="lower left", fontsize=7, frameon=False)
fig.suptitle("Human-read removal vs contaminant share (samples with ≥100 bacterial genus reads). "
             "Adjusted = rank partial correlation controlling depth, WGA, source, tissue, flowcell.",
             x=0.01, ha="left", fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(f"{OUT}/figures/fig1_human_removal_vs_contaminant_share_by_WGA.png", dpi=160)
plt.close(fig)

# ---------------------------------------------------------------- Fig 2: coloured by batch
top = fc_n.index[:6].tolist()
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
for ax, y, lab in [(axes[0], "combined_lr", "log-ratio: contaminant / other bacterial reads"),
                   (axes[1], "combined_pairs", "contaminant reads (pairs, symlog)")]:
    df = rel if y.endswith("lr") else d
    s = df[~df.flowcell.isin(top)]
    ax.scatter(s[X] + eps, s[y], s=14, color=OTHER, alpha=0.7, linewidths=0, label=f"other flowcells (n={len(s)})")
    for i, fc in enumerate(top):
        s = df[df.flowcell == fc]
        ax.scatter(s[X] + eps, s[y], s=16, color=SERIES[i], alpha=0.8, linewidths=0.4,
                   edgecolors=SURFACE, label=f"{fc} (n={len(s)})")
    ax.set_xscale("log")
    if y.endswith("pairs"):
        ax.set_yscale("symlog", linthresh=10)
        ax.set_ylim(bottom=0)
    ax.set_xlabel("reads removed as human (% of pairs entering human removal)")
    ax.set_ylabel(lab)
    annotate(ax, y)
axes[0].set_title("Compositional contaminant load, by flowcell", loc="left")
axes[1].set_title("Absolute contaminant reads, by flowcell", loc="left")
axes[1].legend(loc="lower right", fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(f"{OUT}/figures/fig2_human_removal_vs_contaminants_by_flowcell.png", dpi=160)
plt.close(fig)


# ---------------------------------------------------------------- Fig 3: adjusted (partial) residual ranks
def resid_rank(df, col, covs):
    Z = [np.ones(len(df))]
    for c in covs:
        if pd.api.types.is_numeric_dtype(df[c]):
            Z.append(df[c].values.astype(float))
        else:
            Z += list(pd.get_dummies(df[c], drop_first=True, dtype=float).values.T)
    Z = np.column_stack(Z)
    r = stats.rankdata(df[col])
    return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]


covs = ["log_depth", "wga", "bam", "tissue", "batch"]
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
for ax, (y, t, df) in zip(axes, [("combined_pct", "Contaminant share (%)", rel),
                                 ("combined_pairs", "Contaminant reads (absolute)", d),
                                 ("other_bacteria_pairs", "Non-contaminant bacteria (negative control)", d)]):
    ex, ey = resid_rank(df, X, covs), resid_rank(df, y, covs)
    ax.scatter(ex, ey, s=12, color=SERIES[0], alpha=0.55, linewidths=0)
    b = np.polyfit(ex, ey, 1)
    xs = np.linspace(ex.min(), ex.max(), 50)
    ax.plot(xs, np.polyval(b, xs), color=INK, lw=2)
    ax.set_xlabel("human-removal rank, residual after covariates")
    ax.set_ylabel("outcome rank, residual after covariates")
    ax.set_title(t, loc="left")
    annotate(ax, y)
fig.suptitle("Adjusted association: ranks residualised on depth, WGA, source, tissue and flowcell",
             x=0.01, ha="left", fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(f"{OUT}/figures/fig3_adjusted_partial_residuals.png", dpi=160)
plt.close(fig)

# ---------------------------------------------------------------- Fig 4: per-genus correlations
Gs = G.sort_values("spearman_rho").reset_index(drop=True)
gcol = {"human_associated": SERIES[1], "reagent": SERIES[0], "other": OTHER}
glab = {"human_associated": "human-associated", "reagent": "reagent / kit list", "other": "not on a list"}
fig, axes = plt.subplots(1, 2, figsize=(11, 10), sharey=True)
yy = np.arange(len(Gs))
for ax, col, q, t in [(axes[0], "spearman_rho", "q_bh", "Unadjusted Spearman ρ"),
                      (axes[1], "partial_rho", "partial_q_bh", "Adjusted (depth, WGA, source, tissue, flowcell)")]:
    ax.barh(yy, Gs[col], color=[gcol[g] for g in Gs.group], height=0.72, edgecolor=SURFACE, linewidth=1)
    for i, (v, qq) in enumerate(zip(Gs[col], Gs[q])):
        if qq < 0.05:
            ax.text(v + (0.006 if v >= 0 else -0.006), i, "*", va="center",
                    ha="left" if v >= 0 else "right", color=INK, fontsize=11)
    ax.axvline(0, color=AXIS, lw=1)
    ax.set_xlim(-0.28, 0.28)
    ax.set_title(t, loc="left")
    ax.set_xlabel("correlation of genus CLR with % reads removed as human")
    ax.grid(axis="y", visible=False)
axes[0].set_yticks(yy)
axes[0].set_yticklabels(Gs.genus, fontsize=8)
from matplotlib.patches import Patch
axes[1].legend(handles=[Patch(color=gcol[k], label=glab[k]) for k in gcol] +
               [Patch(color="none", label="* BH q < 0.05")], loc="lower right", fontsize=8, frameon=False)
fig.suptitle(f"Per-genus association with human-read removal ({len(Gs)} genera, prevalence ≥10%, "
             f"n = {int(corr.loc['combined_pct', 'n'])} samples)", x=0.01, ha="left", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(f"{OUT}/figures/fig4_per_genus_correlations.png", dpi=160)
plt.close(fig)

# ---------------------------------------------------------------- Fig 5: what the human signal tracks
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
by_wga(axes[0], d, "cockle_leak_frac", "fraction of run-1 non-host reads re-called as cockle in v2")
axes[0].set_title("Human removal tracks cockle leakage", loc="left")
by_wga(axes[1], d, "kraken_homo_residual_pairs", "residual Kraken2 Homo pairs (v2, symlog)", logy=True)
axes[1].set_title("Human removal vs residual Homo calls", loc="left")
axes[0].legend(loc="lower right", fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(f"{OUT}/figures/fig5_human_signal_diagnostics.png", dpi=160)
plt.close(fig)

# ---------------------------------------------------------------- Fig 6: distribution of human removal
fig, ax = plt.subplots(figsize=(7, 4))
bins = np.logspace(np.log10(eps), np.log10(d[X].max() * 1.1), 50)
ax.hist([d.loc[d.wga == 0, X] + eps, d.loc[d.wga == 1, X] + eps], bins=bins, stacked=True,
        color=[SERIES[0], SERIES[1]], label=["native DNA", "WGA"], edgecolor=SURFACE, linewidth=0.5)
ax.set_xscale("log")
ax.set_xlabel("reads removed as human (% of pairs entering human removal)")
ax.set_ylabel("samples")
ax.set_title(f"Human-read removal per sample (median {d[X].median():.2f}%, n = {len(d)})", loc="left")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(f"{OUT}/figures/fig0_human_removal_distribution.png", dpi=160)
print("figures written")
