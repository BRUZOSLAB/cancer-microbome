#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_strain_slide.py
# Purpose: how alike are bacteria of one lineage between countries? (slide R4c)
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_strain_slide.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_strain_slide.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_strain_slide.py - how alike are bacteria of one lineage between countries? (slide R4c)

Each dot is one pair of countries: consensus differences per 1,000 sites called in both, at least MIN_KB compared. Pools are
one country and year; pools of the same country are left out. Reads were mapped directly, without Kraken, competitively to
all references; '-like' means the closest reference, not a species call. Pairs with 0 differences are drawn at FLOOR. Rates here
are summed over half-pool comparisons; unique-site counts for the key pairs are in strain_test/strain_check4_883425.log.
Data: strain_test/strain_distance2.tsv, strain_distance3.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402

MIN_KB, FLOOR = 20, 0.002
GROUPS = [("Follows collection batch", [("acin_beijerinckii", "Acinetobacter", "beijerinckii-like"), ("steno_nematodicola", "Stenotrophomonas", "nematodicola-like"),
                                        ("pseu_fulva", "Pseudomonas", "fulva-like"), ("steno", "Stenotrophomonas", "bentonitica-like"),
                                        ("pseu_lactis", "Pseudomonas", "lactis-like"), ("acin_johnsonii", "Acinetobacter", "johnsonii-like")]),
          ("Marine genera, for comparison", [("ctl_vibr_splendidus", "Vibrio", "splendidus-like"), ("ctl_vibr_atlanticus", "Vibrio", "atlanticus-like"),
                                             ("ctl_vibr_tasmaniensis", "Vibrio", "tasmaniensis-like"), ("ctl_tena_soleae", "Tenacibaculum", "soleae-like"),
                                             ("ctl_tena_ovolyticum", "Tenacibaculum", "ovolyticum-like")]),
          ("Site-linked genera", [("reni", "Renibacterium sp.", ""), ("ctl_endo_elysicola", "Endozoicomonas", "elysicola-like")])]
d2, d3 = (pd.read_csv(HERE / f"strain_test/strain_distance{n}.tsv", sep="\t") for n in (2, 3))
d = pd.concat([d2, d3[d3.ref.str.startswith("ctl_")]])
y = d.assign(a=d[["c1", "c2"]].min(axis=1), b=d[["c1", "c2"]].max(axis=1)).groupby(["ref", "a", "b"])[["sites", "diff"]].sum().reset_index()
y = y[(y.a.str.split("_").str[0] != y.b.str.split("_").str[0]) & (y.sites >= MIN_KB * 1000)]
y["d"] = 1000 * y["diff"] / y.sites
rows, heads, pos = [], [], 0
for name, items in GROUPS:
    heads.append((pos, name))
    pos += 1
    for ref, genus, like in items:
        rows.append((pos, ref, genus, like))
        pos += 1
    pos += 0.4
fig, ax = plt.subplots(figsize=(150 * ma.MM, 112 * ma.MM), facecolor=ma.SURFACE)
ma.style_axes(ax)
ax.set_xscale("log")
ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
ax.set_axisbelow(True)
rng = np.random.default_rng(1)
out = []
for yi, ref, genus, like in rows:
    x = y[y.ref == ref]
    v = np.maximum(x.d.to_numpy(float), FLOOR)
    ax.scatter(v, yi + rng.uniform(-0.17, 0.17, len(v)), s=11, color=ma.SERIES[0], alpha=0.65, linewidths=0, zorder=3)
    if len(v):
        ax.plot([np.median(v)] * 2, [yi - 0.32, yi + 0.32], color=ma.INK, lw=1.1, zorder=4)
    out.append({"reference": ref, "row": f"{genus} {like}".strip(), "pairs": len(v), "median_per_kb": np.median(x.d) if len(v) else np.nan, "min": x.d.min() if len(v) else np.nan, "max": x.d.max() if len(v) else np.nan, "largest_kb": x.sites.max() / 1000 if len(v) else np.nan})
ax.set_yticks([r[0] for r in rows], [""] * len(rows))
tr = ax.get_yaxis_transform()
for yi, ref, genus, like in rows:
    ax.text(-0.015, yi, f"$\\it{{{genus.replace(' sp.', '')}}}$" + (" sp." if genus.endswith("sp.") else "") + (f" ({like})" if like else ""), transform=tr, ha="right", va="center", fontsize=6.6, color=ma.INK2, clip_on=False)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(FLOOR * 0.7, 25)
ax.set_ylim(pos - 0.2, -0.8)
ax.set_xticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
ax.set_xlabel("Differences per 1,000 bases between two countries (each dot: one pair of countries)")
for yh, name in heads:
    ax.text(-0.52, yh, name, transform=tr, fontsize=7.5, fontweight="bold", color=ma.INK, va="center", ha="left", clip_on=False)
ax.text(0.99, heads[-1][0], "black line: median", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.2, color=ma.INK2)
fig.subplots_adjust(left=0.36, right=0.98, top=0.98, bottom=0.11)
ma.save(fig, HERE / "figures/strain_clone_slide")
t = pd.DataFrame(out)
t.round(4).to_csv(HERE / "figures/strain_clone_slide.tsv", sep="\t", index=False)
print(t.round(3).to_string(index=False))
