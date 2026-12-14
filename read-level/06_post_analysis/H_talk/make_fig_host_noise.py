#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_host_noise.py
# Purpose: false microbe calls on pure cockle DNA, for the three classifiers.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_host_noise.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_host_noise.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_host_noise.py - false microbe calls on pure cockle DNA, for the three classifiers.

Negative control: DNA known to be cockle, so every bacterial/archaeal call is wrong by construction.
  escaped: 2.2 M real read pairs (200k from each of 11 samples, 11 countries) that the second host screen removed
  frags:   2 M error-free 150 bp windows cut from the cockle assembly cockle_V1.2
Metric: (bacteria + archaea calls) / reads. GTDB holds only bacteria and archaea, so every GTDB call counts.
Inputs: B_negative_controls/tables/floor_table.tsv (Kraken2 standard-16 at confidence 0.05, Kaiju nr_euk)
        E_gtdb/rescue/negative_control_summary.tsv (Kraken2 GTDB R226, confidence 0.05)
Outputs: figures/host_noise_slide.{png,svg,tsv}
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
A = HERE.parent
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0", "#ffffff"

f = pd.read_csv(A / "B_negative_controls/tables/floor_table.tsv", sep="\t")
f = f[(f.classifier != "Kraken2 standard-16") | (f.confidence.astype(str) == "0.05")]
f = f[f.input.isin(["escaped", "frags"])]
g = pd.read_csv(A / "E_gtdb/rescue/negative_control_summary.tsv", sep="\t")   # columns: set, input (= read count)

rows = []
for _, r in f.iterrows():
    key = "std" if r.classifier.startswith("Kraken2") else "kaiju"
    rows.append({"input": r.input, "classifier": key, "reads": int(r.reads), "false_calls": int(r.bacteria + r.archaea)})
for _, r in g.iterrows():
    rows.append({"input": r["set"], "classifier": "gtdb", "reads": int(r["input"]), "false_calls": int(r.gtdb_classified)})
d = pd.DataFrame(rows)
d["pct"] = d.false_calls / d.reads * 100
d["one_in"] = (d.reads / d.false_calls).round().astype(int)
d.to_csv(HERE / "figures/host_noise_slide.tsv", sep="\t", index=False, float_format="%.5g")

ORDER = [("std", "Kraken2 + standard database", "used for all figures"),
         ("gtdb", "Kraken2 + GTDB R226", "tested as a check, not used in figures"),
         ("kaiju", "Kaiju + nr_euk", "used only after removing its cockle-noise genera")]
PANELS = [("escaped", "Real reads identified as cockle", "2.2 million, from 11 samples in 11 countries"),
          ("frags", "Pieces cut from the cockle genome", "2 million")]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "text.color": INK, "axes.edgecolor": MUTED,
                     "xtick.color": INK2, "ytick.color": INK})
fig, axes = plt.subplots(1, 2, figsize=(15, 4.6), sharey=True, facecolor=SURF)
ys = [2, 1, 0]
for ax, (key, title, sub) in zip(axes, PANELS):
    x = d[d.input == key].set_index("classifier")
    for y, (c, _, _) in zip(ys, ORDER):
        v = x.at[c, "pct"]
        ax.plot([1e-3, v], [y, y], color=GRID, lw=2, zorder=1, solid_capstyle="butt")
        ax.scatter([v], [y], s=110, color=INK, edgecolors=SURF, linewidths=2, zorder=3)
        txt = f"{v:.3f}%" if v < 0.1 else f"{v:.2f}%"
        ax.text(v * 1.6, y, f"{txt}  (1 in {x.at[c, 'one_in']:,})", va="center", fontsize=11.5, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(1e-3, 300)
    ax.set_xticks([0.001, 0.01, 0.1, 1, 10, 100], ["0.001%", "0.01%", "0.1%", "1%", "10%", "100%"])
    ax.set_ylim(-0.6, 2.6)
    ax.set_title(title, loc="left", fontsize=14, fontweight="bold", pad=24)
    ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=11, color=INK2)
    ax.set_xlabel("pure cockle reads called a bacterium or archaeon (log scale)", fontsize=11, color=INK2)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
axes[0].set_yticks(ys)
axes[0].set_yticklabels([""] * 3)
for y, (_, name, role) in zip(ys, ORDER):
    axes[0].text(-0.03, y + 0.13, name, transform=axes[0].get_yaxis_transform(), ha="right", va="center", fontsize=12.5, color=INK)
    axes[0].text(-0.03, y - 0.2, role, transform=axes[0].get_yaxis_transform(), ha="right", va="center", fontsize=10.5, color=INK2)
fig.tight_layout(w_pad=3)
fig.subplots_adjust(left=0.27)
for ext in ("png", "svg"):
    fig.savefig(HERE / f"figures/host_noise_slide.{ext}", dpi=200, facecolor=SURF)
print(d.to_string(index=False))
