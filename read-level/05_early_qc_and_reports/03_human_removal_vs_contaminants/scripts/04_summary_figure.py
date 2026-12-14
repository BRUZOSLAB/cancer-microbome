#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04_summary_figure.py
# Purpose: One summary figure for talks.
# Inputs:  tables/.
# Outputs: figures/SUMMARY_human_removal_vs_contaminants.{png,pdf}.
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/03_human_removal_vs_contaminants/scripts/04_summary_figure.py
# ------------------------------------------------------------------------------
"""One summary figure for talks. Run: see the header above."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/human_removal_vs_contaminants")
# Palette: same as 03_figures.py (light mode)
SURFACE = "#fcfcfb"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUE, ORANGE = "#2a78d6", "#eb6834"
plt.rcParams.update({"figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                     "axes.titlelocation": "left"})

d = pd.read_csv(f"{OUT}/tables/per_sample_human_removal_and_contaminants.tsv", sep="\t")
corr = pd.read_csv(f"{OUT}/tables/stats_correlations.tsv", sep="\t").set_index("outcome")
PK = "partial[depth+WGA+source+tissue+batch]"
X = "human_pct_of_input"
rel = d[d.bacterial_genus_pairs >= 100]
COCKLE_BG = 0.33  # % "human" calls from pure cockle DNA (calibration)


def fmt_p(p):
    return "p < 0.0001" if p < 1e-4 else f"p = {p:.3f}" if p < 0.01 else f"p = {p:.2f}"


def stat(outcome, adjusted):
    r = corr.loc[outcome]
    if adjusted:
        lo, hi = (float(v) for v in r[f"{PK}_ci"].split(" to "))
        return r[f"{PK}_r"], r[f"{PK}_p"], lo, hi
    return r.spearman_rho, r.spearman_p, r.boot_ci_lo, r.boot_ci_hi


def header(ax, title, verdict, detail=None):
    """Panel title, bold verdict and optional stats line, stacked above the axes at fixed point offsets."""
    lines = [(title, 13, "bold", INK, 50), (verdict, 12, "bold", INK2, 30)]
    if detail:
        lines.append((detail, 10.5, "normal", INK2, 10))
    for text, size, weight, color, dy in lines:
        ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(0, dy), textcoords="offset points",
                    ha="left", va="bottom", fontsize=size, fontweight=weight, color=color)


fig = plt.figure(figsize=(18, 7.6))
gs = fig.add_gridspec(1, 2, wspace=0.22, left=0.06, right=0.595, top=0.74, bottom=0.17)
gs_c = fig.add_gridspec(1, 1, left=0.76, right=0.975, top=0.74, bottom=0.17)

# ---- A and B: scatter + binned median trend -----------------------------------------------------
scatter_panels = [
    ("A", "human_assoc_pct", "Human-associated bacteria\n(skin, mouth, gut)", "No link"),
    ("B", "reagent_pct", "Lab-kit contaminant bacteria", "Weak link, gone after adjusting"),
]
for i, (tag, col, name, verdict) in enumerate(scatter_panels):
    ax = fig.add_subplot(gs[0, i])
    x, y = rel[X], rel[col]
    ax.scatter(x, y, s=16, color=BLUE, alpha=0.35, linewidths=0, zorder=2)
    # median of y within 10 equal-size bins of x
    bins = pd.qcut(x, 10, duplicates="drop")
    med = rel.groupby(bins, observed=True).agg(xm=(X, "median"), ym=(col, "median"))
    ax.plot(med.xm, med.ym, color=INK, lw=2, marker="o", ms=6, mfc=INK, mec=SURFACE, mew=1.5, zorder=4)
    # samples with likely real human DNA
    hi = rel[x > 5]
    ax.scatter(hi[X], hi[col], s=70, facecolors="none", edgecolors=ORANGE, linewidths=2, zorder=5)
    ax.axvline(COCKLE_BG, color=MUTED, lw=1.2, ls=(0, (4, 3)), zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(0.008, 60)
    ax.set_xticks([0.01, 0.1, 1, 10])
    ax.set_xticklabels(["0.01%", "0.1%", "1%", "10%"])
    ax.set_ylim(-3, 103)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_yticklabels([f"{v}%" for v in [0, 25, 50, 75, 100]])
    ax.set_xlabel("Reads removed as human (% of reads entering the human filter)")
    ax.set_ylabel(f"{name.splitlines()[0]}\n(% of bacterial reads)" if i == 0 else "% of bacterial reads")

    r0, p0, *_ = stat(col, False)
    r1, p1, *_ = stat(col, True)
    header(ax, f"{tag}   {name.replace(chr(10), ' ')}", verdict,
           f"Raw ρ = {r0:+.2f} ({fmt_p(p0)})   ·   Adjusted* ρ = {r1:+.2f} ({fmt_p(p1)})")
    ax.text(COCKLE_BG * 1.1, 101, "pure cockle DNA\ngives ~0.33%", fontsize=9, color=MUTED, va="top")
    if i == 0:
        ax.annotate("4 samples with likely\nreal human DNA", xy=(hi[X].min(), hi[col].iloc[hi[X].argmin()]),
                    xytext=(1.2, 72), fontsize=9.5, color=INK2,
                    arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1.2))

# ---- C: forest plot of raw vs adjusted correlations ---------------------------------------------
ax = fig.add_subplot(gs_c[0, 0])
rows = [
    ("human_assoc_pct", "Human-associated bacteria (%)"),
    ("reagent_pct", "Lab-kit contaminants (%)"),
    ("combined_pct", "All contaminants (%)"),
    ("combined_pairs", "All contaminants (read count)"),
    ("other_bacteria_pairs", "Other bacteria (read count)\n— comparison group"),
    ("cockle_leak_frac", "Leftover cockle DNA\nafter first host filter"),
]
ypos = np.arange(len(rows))[::-1].astype(float)
ypos[-1] -= 0.5  # gap before the cockle row
ax.axvspan(-0.1, 0.1, color=GRID, alpha=0.6, lw=0, zorder=0)
ax.axvline(0, color=AXIS, lw=1, zorder=1)
ax.text(0, ypos[0] + 0.75, "negligible\n(|ρ| < 0.1)", ha="center", va="bottom", fontsize=9, color=MUTED)
for yp, (key, label) in zip(ypos, rows):
    for adj, color, dy in [(False, MUTED, 0.17), (True, BLUE, -0.17)]:
        r, p, lo, hi = stat(key, adj)
        ax.plot([lo, hi], [yp + dy] * 2, color=color, lw=2, solid_capstyle="round", zorder=2)
        ax.plot(r, yp + dy, "o", ms=9, color=color, mec=SURFACE, mew=1.5, zorder=3)
    r, p, *_ = stat(key, True)
    ax.text(0.61, yp - 0.17, f"{r:+.2f}", va="center", ha="right", fontsize=10.5, color=INK, fontweight="bold")
ax.text(0.61, ypos[0] + 0.75, "Adjusted ρ", ha="right", va="bottom", fontsize=9, color=MUTED)
ax.set_yticks(ypos)
ax.set_yticklabels([lab for _, lab in rows])
ax.tick_params(axis="y", length=0)
ax.grid(axis="y", visible=False)
ax.set_xlim(-0.25, 0.63)
ax.set_ylim(ypos[-1] - 0.7, ypos[0] + 1.4)
ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_xlabel("Correlation with human removal (Spearman ρ, 95% CI)")
header(ax, "C   What rises with the \"human\" signal?", "Only leftover cockle DNA clearly does")
ax.legend(handles=[Line2D([], [], color=MUTED, marker="o", lw=2, ms=8, label="Raw"),
                   Line2D([], [], color=BLUE, marker="o", lw=2, ms=8, label="Adjusted*")],
          loc="lower left", frameon=False, fontsize=10)

# ---- headline and footnote ----------------------------------------------------------------------
fig.text(0.06, 0.95, "Is the amount of DNA removed as human linked to contaminant bacteria?  No meaningful link.",
         fontsize=17, fontweight="bold", color=INK, ha="left")
fig.text(0.06, 0.895, "Contaminant levels barely change with the \"human\" signal; that signal mainly tracks "
         "cockle DNA left over after the first host filter, not human handling.",
         fontsize=12, color=INK2, ha="left")
fig.text(0.06, 0.025,
         f"n = {len(rel)} samples (≥100 bacterial reads; read-count rows n = {len(d)}).  Dots in A–B = samples; "
         "black line = median in 10 equal-size groups;  orange rings = 4 samples above 5% (likely real human DNA).  ρ = Spearman correlation.\n"
         "*Adjusted for sequencing depth, whole-genome amplification (WGA), data source (FASTQ/BAM), tissue and "
         "sequencing batch (flowcell).",
         fontsize=9.5, color=MUTED, ha="left", va="bottom", linespacing=1.5)

for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/figures/SUMMARY_human_removal_vs_contaminants.{ext}", dpi=300)
print("saved")
