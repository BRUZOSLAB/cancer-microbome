#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_renibacterium_bin.py
# Purpose: GC and coverage of the Kraken-free assembly of the six Renibacterium
#          samples (slide 3). All refined reads were assembled with no
#          taxonomic selection. Contigs >= 2.5 kb; the highlighted bin comes
#          from clustering depth across samples and GC only, so neither Kraken2
#          nor the reference made it. Inputs:
#          C_contam_misassign/mags/stress_test/work_b/full_contigs.tsv,
#          unbiased_cluster_0.fa.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_renibacterium_bin.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_renibacterium_bin.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_renibacterium_bin.py - GC and coverage of the Kraken-free assembly of the six Renibacterium samples
(slide 3). All refined reads were assembled with no taxonomic selection. Contigs >= 2.5 kb; the highlighted
bin comes from clustering depth across samples and GC only, so neither Kraken2 nor the reference made it.
Inputs: C_contam_misassign/mags/stress_test/work_b/full_contigs.tsv, unbiased_cluster_0.fa.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
T = HERE.parent / "C_contam_misassign/mags/stress_test"
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette, rcParams, save)

c = pd.read_csv(T / "work_b/full_contigs.tsv", sep="\t").set_index("contig")
ids = {l[1:].split()[0] for l in open(T / "unbiased_cluster_0.fa") if l[0] == ">"}
SAMPLES = list(c.columns[2:])
c["depth_sum"] = c[SAMPLES].sum(axis=1)
RRNA = "k141_110843"
d = c[(c.length >= 2500) & (c.depth_sum >= 0.1)]
inb = d.index.isin(ids)
fig, ax = plt.subplots(figsize=(110 * ma.MM, 78 * ma.MM), facecolor=ma.SURFACE)
ma.style_axes(ax)
ax.grid(True, color=ma.GRID, linewidth=0.4)
ax.set_axisbelow(True)
sz = np.sqrt(d.length.to_numpy()) / 12
ax.scatter(d.gc[~inb] * 100, d.depth_sum[~inb], s=sz[~inb], color=ma.MUTED, alpha=0.4, linewidths=0, zorder=2)
ax.scatter(d.gc[inb] * 100, d.depth_sum[inb], s=sz[inb], color=ma.SERIES[0], alpha=0.75, linewidths=0, zorder=3)
r = c.loc[RRNA]
ax.scatter([r.gc * 100], [r.depth_sum], s=26, facecolors="none", edgecolors=ma.INK, linewidths=0.9, zorder=4)
ax.annotate("rRNA contig, about 2× bin depth\n(16S 99.2%, 23S 99.3% to $\\mathit{R.\\ salmoninarum}$)", (r.gc * 100, r.depth_sum), xytext=(44.5, r.depth_sum * 12),
            fontsize=6, color=ma.INK2, arrowprops=dict(arrowstyle="-", color=ma.INK2, lw=0.5),
            bbox=dict(boxstyle="square,pad=0.2", fc=ma.SURFACE, ec="none"))
ax.set_yscale("log")
ax.set_xlabel("GC (%)")
ax.set_ylabel("Depth, summed over the six samples (×)")
ax.set_title(f"Blue: bin, {int(d.length[inb].sum()) / 1e6:.2f} Mb in {int(inb.sum())} contigs ≥ 2.5 kb.  Gray: other contigs ≥ 2.5 kb in the assembly",
             loc="left", fontsize=6, color=ma.INK2)
ma.save(fig, HERE / "figures/renibacterium_bin_gc_depth")
print("bin contigs", int(inb.sum()), "bp", int(d.length[inb].sum()), "cluster ids", len(ids), "median gc", round(d.gc[inb].median(), 3), "median summed depth", round(d.depth_sum[inb].median(), 2))
print("rRNA contig in bin:", RRNA in ids, "| length", int(r.length), "| rRNA depth / bin median per sample:", (c.loc[RRNA, SAMPLES].astype(float) / c.loc[list(ids), SAMPLES].median()).round(2).to_dict())
print("contigs not shown (summed depth < 0.1):", int(((c.length >= 2500) & (c.depth_sum < 0.1)).sum()))
