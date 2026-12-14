#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_batch_signal.py
# Purpose: the genera that follow the collection batch (slide R4b).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_batch_signal.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_batch_signal.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_batch_signal.py - the genera that follow the collection batch (slide R4b).

Healthy foot, the 5 flowcells that carry both collection periods, so the sequencing run is the same on both sides. Top
block: genera with status 'follows collection batch'. Bottom block: the marine comparison genera, fixed before the result
(origin_tests.py) plus Endozoicomonas and Arcobacteraceae. Numbers from origin_era.tsv; at right, all healthy foot samples.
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
import make_atlas as ma  # noqa: E402

COMPARE = ["Vibrio", "Endozoicomonas", "Arcobacteraceae", "Shewanella", "Tenacibaculum", "Pseudoalteromonas", "Sulfitobacter", "Polaribacter"]
e = pd.read_csv(HERE / "origin_era.tsv", sep="\t").set_index("genus")
c = pd.read_csv(HERE / "contamination_categories.tsv", sep="\t", keep_default_na=False)
batch = c[c.status == "follows collection batch"].taxon_name.tolist()
top = e.loc[batch].sort_values("same_fc_early_%", ascending=False)
low = e.loc[COMPARE].sort_values("same_fc_early_%", ascending=False)
y, rows, heads = 0, [], []
for name, blk in (("Follows collection batch", top), ("Marine genera, for comparison", low)):
    heads.append((y, name))
    y += 1
    for g, r in blk.iterrows():
        rows.append((y, g, r))
        y += 1
    y += 0.4
fig, ax = plt.subplots(figsize=(150 * ma.MM, 112 * ma.MM), facecolor=ma.SURFACE)
ma.style_axes(ax)
ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
ax.set_axisbelow(True)
for yi, g, r in rows:
    a, b = r["same_fc_early_%"], r["same_fc_late_%"]
    ax.plot([a, b], [yi, yi], color=ma.AXIS, lw=1.2, zorder=2, solid_capstyle="round")
    ax.scatter(a, yi, s=26, color=ma.SERIES[0], linewidths=0.8, edgecolors=ma.SURFACE, zorder=3)
    ax.scatter(b, yi, s=26, color=ma.SERIES[1], linewidths=0.8, edgecolors=ma.SURFACE, zorder=3)
    ax.text(102, yi, f"{r.all_early}  vs  {r.all_late}", va="center", ha="left", fontsize=6.2, color=ma.INK2, clip_on=False)
ax.set_yticks([r[0] for r in rows], [r[1] for r in rows], fontstyle="italic")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(-2, 100)
ax.set_ylim(y - 0.2, -0.8)
ax.set_xlabel("Healthy foot samples with the genus detected (%), same 5 flowcells")
for yh, name in heads:
    ax.text(-0.27, yh, name, transform=ax.get_yaxis_transform(), fontsize=7.5, fontweight="bold", color=ma.INK, va="center", ha="left", clip_on=False)
ax.text(102, heads[0][0] - 0.3, "All samples", va="center", ha="left", fontsize=6.2, fontweight="bold", color=ma.INK, clip_on=False)
ax.text(102, heads[0][0] + 0.25, "2017–18 vs 2019–20", va="center", ha="left", fontsize=6.2, color=ma.INK2, clip_on=False)
n_e, n_l = int(e.loc["Stenotrophomonas", "all_early"].split("/")[1]), int(e.loc["Stenotrophomonas", "all_late"].split("/")[1])
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=ma.SERIES[0], label="collected 2017–18 (n = 101)"), Line2D([], [], marker="o", ls="", color=ma.SERIES[1], label="collected 2019–20 (n = 61)")],
          frameon=False, loc="lower right", labelcolor=ma.INK2)
fig.subplots_adjust(left=0.24, right=0.80, top=0.98, bottom=0.11)
ma.save(fig, HERE / "figures/batch_signal_slide")
pd.DataFrame([{"genus": g, "same_fc_early_%": r["same_fc_early_%"], "same_fc_late_%": r["same_fc_late_%"], "all_early": r.all_early, "all_late": r.all_late, "q_era": r.q} for _, g, r in rows]).to_csv(HERE / "figures/batch_signal_slide.tsv", sep="\t", index=False)
print("periods", n_e, n_l, batch)
