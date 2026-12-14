#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_tissue_spain.py
# Purpose: tissue_vs_cancer_detection restricted to Spain (slide R8).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_tissue_spain.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_tissue_spain.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_tissue_spain.py - tissue_vs_cancer_detection restricted to Spain (slide R8).

All 6 healthy haemolymph samples are Spanish and these genera vary strongly by country, so the like-for-like
comparison is within Spain. Same rule as the atlas (column `detected`). Dot = share of samples, line =
Wilson 95% interval, text = detected / samples. Colour = library prep.
Input: C_contam_misassign/tables/genus_counts_long.tsv, samples_all.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
C = HERE.parent / "C_contam_misassign"
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette, rcParams, wilson, save)

GENERA = ["Acinetobacter", "Stenotrophomonas", "Psychrobacter"]
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
s = s[s.country_name == "Spain"]
G = [("Healthy foot, native", (s.tissue == "healthy_foot"), "native"),
     ("Host tissue of tumor animals, native", (s.group == "host") & (s.dna_prep == "native"), "native"),
     ("Tumor hemolymph, native", (s.group == "tumour") & (s.dna_prep == "native"), "native"),
     ("Tumor hemolymph, WGA", (s.group == "tumour") & (s.dna_prep == "wga"), "WGA"),
     ("Healthy hemolymph, WGA", (s.group == "healthy") & (s.tissue_name == "haemolymph"), "WGA")]
COL = {"native": ma.SERIES[0], "WGA": ma.SERIES[1]}
fig, axes = plt.subplots(1, 3, sharey=True, figsize=(183 * ma.MM, 62 * ma.MM), facecolor=ma.SURFACE, gridspec_kw={"wspace": 0.12})
y = np.arange(len(G))[::-1]
rows = []
for ax, gen in zip(axes, GENERA):
    ma.style_axes(ax)
    ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
    ax.set_axisbelow(True)
    det = set(g[(g.taxon_name == gen) & g.detected.astype(bool)].sample_code)
    for yi, (lab, mask, prep) in zip(y, G):
        ix = s.index[mask]
        n, k = len(ix), int(ix.isin(det).sum())
        lo, hi = ma.wilson(np.array([k], float), np.array([n], float))
        ax.plot([lo[0] * 100, hi[0] * 100], [yi, yi], color=COL[prep], lw=1.2, solid_capstyle="butt", zorder=2)
        ax.scatter([k / n * 100], [yi], s=22, color=COL[prep], edgecolors=ma.SURFACE, linewidths=0.6, zorder=3, clip_on=False)
        ax.text(min(max(k / n * 100, 6), 92), yi + 0.2, f"{k}/{n}", ha="center", va="bottom", fontsize=6, color=ma.INK2)
        rows.append(dict(genus=gen, group=lab, prep=prep, k=k, n=n, pct=round(k / n * 100, 1), lo=round(lo[0] * 100, 1), hi=round(hi[0] * 100, 1)))
    ax.axhline((y[1] + y[2]) / 2, color=ma.AXIS, lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(0, 100)
    ax.set_xticks(range(0, 101, 25))
    ax.set_xlabel("Samples with genus detected (%)")
    ax.set_title(gen, fontstyle="italic", color=ma.INK, fontsize=8, loc="left")
axes[0].set_yticks(y, [lab for lab, *_ in G])
axes[0].spines["left"].set_visible(False)
axes[0].set_ylim(-0.5, len(G) - 0.35)
fig.text(0.5, 1.03, "Spain only: all 6 healthy hemolymph samples are Spanish", ha="center", va="bottom", fontsize=7, color=ma.INK2)
fig.legend(handles=[Line2D([0], [0], marker="o", color=COL[k], lw=1.2, markersize=4, label=f"{k} library prep") for k in ("native", "WGA")],
           loc="lower center", ncol=2, frameon=False, labelcolor=ma.INK2, bbox_to_anchor=(0.5, -0.17))
out = HERE / "figures"
ma.save(fig, out / "tissue_vs_cancer_spain")
t = pd.DataFrame(rows)
t.to_csv(out / "tissue_vs_cancer_spain.tsv", sep="\t", index=False)
print(t.to_string(index=False))
