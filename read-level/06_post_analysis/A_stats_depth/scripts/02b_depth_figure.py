#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02b_depth_figure.py
# Purpose: T1 figure: N by tissue x disease x prep for all 563 samples (reads
#          T1_depth/depth_per_sample.tsv).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/02b_depth_figure.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/02b_depth_figure.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T1 figure: N by tissue x disease x prep for all 563 samples (reads T1_depth/depth_per_sample.tsv)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT
OUTD = OUT / "T1_depth"
dep = pd.read_csv(OUTD / "depth_per_sample.tsv", sep="\t")
dep["group"] = dep.tissue + "|" + dep.disease_status + "|" + dep.dna_prep
P10 = int(np.floor(dep.N.quantile(.1)))
SURFACE, INK2, MUTED, GRID = "#fcfcfb", "#52514e", "#898781", "#e1e0d9"
SERIES = {"healthy": "#2a78d6", "tumor": "#eb6834", "matched host": "#1baf7a", "unmatched host": "#4a3aa7"}
order = (dep.groupby("group").N.median().sort_values().index.tolist())
fig, ax = plt.subplots(figsize=(8.6, 0.32 * len(order) + 1.2), facecolor=SURFACE)
ax.set_facecolor(SURFACE)
jit = np.random.default_rng(1)
for i, g in enumerate(order):
    x = dep[dep.group == g]
    col = SERIES[x.disease_status.iloc[0]]
    ax.scatter(x.N.clip(lower=1), i + jit.uniform(-0.28, 0.28, len(x)), s=8, color=col, alpha=0.55,
               edgecolor="none")
    ax.plot([x.N.median()] * 2, [i - 0.38, i + 0.38], color="#0b0b0b", lw=1.5)
labels = [f"{g.split('|')[0]} · {g.split('|')[1]} · {g.split('|')[2]} (n={int((dep.group == g).sum())})" for g in order]
ax.set_yticks(range(len(order)), labels, color=INK2, fontsize=7)
ax.set_xscale("log")
vlines = []
for t, ls, lab in [(P10, "--", f"lower decile, N = {P10}"), (1000, ":", "N = 1,000 (10 reads = 1%)")]:
    vlines.append(ax.axvline(t, color=MUTED, ls=ls, lw=1, label=lab))
ax.set_xlabel("N, genus-resolved microbial reads (Kraken2 conf 0.05; log scale)", color=INK2, fontsize=8)
ax.grid(axis="x", color=GRID, lw=0.5)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in SERIES.items()]
handles.append(plt.Line2D([], [], color="#0b0b0b", lw=1.5, label="median"))
handles += vlines
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7)
ax.set_title("Microbial depth N by tissue · disease · prep, all 563 samples", fontsize=9, color="#0b0b0b", loc="left")
fig.tight_layout()
fig.savefig(OUTD / "N_by_group.png", dpi=300, facecolor=SURFACE)
fig.savefig(OUTD / "N_by_group.svg", facecolor=SURFACE)
