#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_tissue_vs_cancer.py
# Purpose: the one new figure for the talk (slide R8).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_tissue_vs_cancer.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_tissue_vs_cancer.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_tissue_vs_cancer.py - the one new figure for the talk (slide R8).

Share of samples in which each of the three genera that are 'lower in tumour' in the paired test
is detected, by group. Dot = detection prevalence, line = Wilson 95% interval. Haemolymph groups
(healthy or tumour) are low; solid-tissue groups are high. Colour = library prep.

Detection: the atlas v5 rule (Kraken2, Kaiju or merged counts, each >= 10 reads AND >= 1% of the
sample's genus-resolved reads), the same "detected" as every atlas figure.
Input: check_genus_by_group_v5.tsv (from audit_numbers.py; built on C_contam_misassign/tables/
genus_counts_long.tsv, which reproduces atlas/tables/atlas_genus.tsv exactly). Style: atlas/make_atlas.py palette and rcParams.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette, rcParams, wilson, save)

GENERA = ["Acinetobacter", "Stenotrophomonas", "Psychrobacter"]
GROUPS = [  # (group key, label, prep, tissue class)
    ("healthy_foot_native", "Healthy foot", "native", "solid"),
    ("host_tissue_native", "Host tissue of tumor animals", "native", "solid"),
    ("tumour_haemolymph_native", "Tumor hemolymph", "native", "haem"),
    ("tumour_haemolymph_wga", "Tumor hemolymph", "WGA", "haem"),
    ("healthy_haemolymph_wga", "Healthy hemolymph", "WGA", "haem"),
]
COL = {"native": ma.SERIES[0], "WGA": ma.SERIES[1]}

d = pd.read_csv(HERE / "check_genus_by_group_v5.tsv", sep="\t")
fig, axes = plt.subplots(1, 3, sharey=True, figsize=(183 * ma.MM, 62 * ma.MM), facecolor=ma.SURFACE,
                         gridspec_kw={"wspace": 0.12})
y = np.arange(len(GROUPS))[::-1]
rows = []
for ax, gen in zip(axes, GENERA):
    ma.style_axes(ax)
    ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
    ax.set_axisbelow(True)
    for yi, (key, label, prep, cls) in zip(y, GROUPS):
        r = d[(d.group == key) & (d.genus == gen)].iloc[0]
        n = int(r.n)
        k = int(r.k)
        lo, hi = ma.wilson(np.array([k], float), np.array([n], float))
        p = k / n * 100
        ax.plot([lo[0] * 100, hi[0] * 100], [yi, yi], color=COL[prep], lw=1.2, solid_capstyle="butt", zorder=2)
        ax.scatter([p], [yi], s=22, color=COL[prep], edgecolors=ma.SURFACE, linewidths=0.6, zorder=3)
        rows.append({"genus": gen, "group": key, "n": n, "k_detected": k, "prevalence_pct": p,
                     "wilson_lo_pct": lo[0] * 100, "wilson_hi_pct": hi[0] * 100})
    ax.axhline((y[1] + y[2]) / 2, color=ma.AXIS, lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(0, 100)
    ax.set_xticks(range(0, 101, 25))
    ax.set_xlabel("Samples with genus detected (%)")
    ax.set_title(gen, fontstyle="italic", color=ma.INK, fontsize=8, loc="left")

n_of = {key: int(d[d.group == key].n.iloc[0]) for key, *_ in GROUPS}
axes[0].set_yticks(y, [f"{label} (n = {n_of[key]})" for key, label, *_ in GROUPS])
axes[0].spines["left"].set_visible(False)
axes[0].text(0.01, (y[1] + y[2]) / 2 + 0.12, "solid tissue", transform=axes[0].get_yaxis_transform(),
             color=ma.MUTED, fontsize=6, va="bottom")
axes[0].text(0.01, (y[1] + y[2]) / 2 - 0.12, "hemolymph", transform=axes[0].get_yaxis_transform(),
             color=ma.MUTED, fontsize=6, va="top")
handles = [Line2D([0], [0], marker="o", color=COL[k], lw=1.2, markersize=4, label=f"{k} library prep")
           for k in ("native", "WGA")]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, labelcolor=ma.INK2,
           bbox_to_anchor=(0.5, -0.17))
out = HERE / "figures"
out.mkdir(exist_ok=True)
ma.save(fig, out / "tissue_vs_cancer_detection")
pd.DataFrame(rows).to_csv(out / "tissue_vs_cancer_detection.tsv", sep="\t", index=False, float_format="%.3g")
print(pd.DataFrame(rows).round(1).to_string(index=False))
