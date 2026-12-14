#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_hemolymph.py
# Purpose: healthy hemolymph alone: genera detected in at least 3 of the 6
#          samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_hemolymph.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_hemolymph.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_hemolymph.py - healthy hemolymph alone: genera detected in at least 3 of the 6 samples.

Same numbers as the tissue map (atlas_genus.tsv, tissue = haemolymph; rule >= 10 reads and >= 1% of genus-resolved reads).
Hemolymph is whole-genome amplified (WGA), so bubble size = prevalence only, no abundance colour (gray).
Second column: how many of the detections BLAST confirmed (detections_genus_long.tsv, blast_approved).
Outputs: figures/bubble_hemolymph.{png,svg,tsv}
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.lines
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402
import make_bubble as mb  # noqa: E402

MIN_DET = 3
a = pd.read_csv(HERE.parent.parent / "atlas/tables/atlas_genus.tsv", sep="\t")
h = a[(a.tissue == "haemolymph") & (a.n_detected >= MIN_DET)].sort_values(["n_detected", "taxon_name"], ascending=[False, True])
n = int(h.n_samples.iloc[0])
d = pd.read_csv(HERE.parent.parent / "atlas/tables/detections_genus_long.tsv", sep="\t", low_memory=False)
d = d[d.detected & (d.tissue == "haemolymph")]
conf = d.groupby("taxon_id").blast_approved.sum()
h = h.assign(blast_confirmed=h.taxon_id.map(conf).astype(int))
h[["taxon_name", "n_samples", "n_detected", "prevalence", "blast_confirmed"]].to_csv(
    HERE / "figures/bubble_hemolymph.tsv", sep="\t", index=False)

fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(h) + 1.9), facecolor=ma.SURFACE)
ax.set_facecolor(ma.SURFACE)
for i, r in enumerate(h.itertuples()):
    ax.axhline(i, color=ma.GRID, linewidth=0.5, zorder=0)
    ax.scatter([0], [i], s=r.prevalence * 700, color=mb.NO_ABUNDANCE, edgecolors=ma.SURFACE, linewidths=0.5, zorder=3)
    ax.text(0.28, i, f"{r.n_detected}/{n}", va="center", fontsize=10, color=ma.INK2)
    ax.text(0.8, i, f"{r.blast_confirmed}/{r.n_detected}", va="center", fontsize=10, color=ma.INK)
ax.set_ylim(len(h) - 0.5, -0.5)
ax.set_xlim(-0.4, 1.1)
ax.set_yticks(range(len(h)), h.taxon_name, fontstyle="italic", fontsize=11)
ax.set_xticks([0, 0.8], [f"Detected\n(of {n} samples)", "Confirmed\nby BLAST"], fontsize=10)
ax.xaxis.tick_top()
ax.tick_params(length=0, colors=ma.INK)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_title(f"Healthy hemolymph, n = {n} (amplified)", loc="left", fontsize=12, color=ma.INK, pad=44)
hs = [matplotlib.lines.Line2D([], [], linestyle="none", marker="o", markersize=np.sqrt(v / 100 * 700), markerfacecolor=mb.NO_ABUNDANCE,
                              markeredgecolor="none", label=f"{v}%") for v in (33, 67, 100)]
fig.legend(handles=hs, title="Prevalence", ncol=3, loc="lower left", bbox_to_anchor=(0.02, 0.0), frameon=False, columnspacing=2.2, handletextpad=0.8, labelspacing=1, labelcolor=ma.INK2, fontsize=9, title_fontsize=9)
fig.subplots_adjust(left=0.3, right=0.97, top=0.70, bottom=0.2)
for ext in ("png", "svg"):
    fig.savefig(HERE / f"figures/bubble_hemolymph.{ext}", dpi=200, facecolor=ma.SURFACE)
print(h[["taxon_name", "n_detected", "blast_confirmed"]].to_string(index=False))
