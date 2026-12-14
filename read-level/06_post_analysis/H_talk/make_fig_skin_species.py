#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_skin_species.py
# Purpose: Species behind the four human-skin genera in the 38 tumor/host
#          pairs, hemolymph vs solid tissue.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_skin_species.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_skin_species.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Species behind the four human-skin genera in the 38 tumor/host pairs, hemolymph vs solid tissue.

Data: Bracken species calls (results/09_tables/counts_long.parquet); pairs from results/10_pairs/pairs.tsv.
Rows: top 5 species per genus by reads (all 76 samples), plus the rest combined.
Bars: number of the 38 hemolymph (tumor) and 38 solid-tissue (host) samples with >= 1 read of the species.
Habitat tag in the label = literature habitat (general knowledge, not tested here); unclear ones get no tag.
Outputs: figures/fig_skin_species.{png,svg}, figures/fig_skin_species_data.tsv (every plotted number).
"""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
OUT = ROOT / "analysis_20261016" / "H_talk" / "figures"
OUT.mkdir(exist_ok=True)

GENERA = ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Streptococcus"]
TOP = 5
SKIN, MOUTH = "skin", "mouth/throat"
HABITAT = {
    "Cutibacterium acnes": SKIN, "Cutibacterium granulosum": SKIN, "Cutibacterium avidum": SKIN,
    "Staphylococcus epidermidis": SKIN, "Staphylococcus capitis": SKIN, "Staphylococcus hominis": SKIN,
    "Staphylococcus warneri": SKIN, "Staphylococcus aureus": SKIN,
    "Corynebacterium tuberculostearicum": SKIN,
    "Corynebacterium diphtheriae": MOUTH, "Corynebacterium matruchotii": MOUTH,
    "Streptococcus sanguinis": MOUTH, "Streptococcus oralis": MOUTH, "Streptococcus mitis": MOUTH,
}
C_HEMO, C_TISS = "#2a78d6", "#eb6834"
INK, INK2, SURF, GRID = "#0b0b0b", "#52514e", "#ffffff", "#e6e5e0"

pairs = pd.read_csv(ROOT / "results" / "10_pairs" / "pairs.tsv", sep="\t")
HEMO, TISS = set(pairs.tumour_code), set(pairs.host_code)
N = len(pairs)
c = pd.read_parquet(ROOT / "results" / "09_tables" / "counts_long.parquet")
c = c[c.sample_code.isin(HEMO | TISS) & (c.method == "bracken") & (c.reads > 0)]

rows, meta = [], {}
for g in GENERA:
    gen = c[(c["rank"] == "genus") & (c.taxon_name == g)]
    sp = c[(c["rank"] == "species") & c.taxon_name.str.startswith(g + " ")]
    meta[g] = (gen.sample_code.isin(HEMO).sum(), gen.sample_code.isin(TISS).sum())
    order = sp.groupby("taxon_name").reads.sum().sort_values(ascending=False)
    groups = [(n, [n]) for n in order.index[:TOP]]
    if len(order) > TOP:
        groups.append((f"{len(order) - TOP} other species", list(order.index[TOP:])))
    for label, members in groups:
        s = sp[sp.taxon_name.isin(members)]
        rows.append({"genus": g, "species": label, "reads": int(s.reads.sum()),
                     "hemolymph_samples": s[s.sample_code.isin(HEMO)].sample_code.nunique(),
                     "tissue_samples": s[s.sample_code.isin(TISS)].sample_code.nunique(),
                     "habitat": HABITAT.get(label, "")})
d = pd.DataFrame(rows)
d.to_csv(OUT / "fig_skin_species_data.tsv", sep="\t", index=False)


def short(s, g):
    if s.startswith(g + " sp. "):
        tag = s.split(" sp. ", 1)[1]
        return f"{g[0]}. sp. ({tag})" if len(tag) <= 10 else f"{g[0]}. sp. (unnamed)"
    return s.replace(g + " ", g[0] + ". ")


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": INK2,
                     "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK})
fig, axes = plt.subplots(2, 2, figsize=(15, 9), facecolor=SURF)
H = 0.36
for ax, g in zip(axes.flat, GENERA):
    x = d[d.genus == g].iloc[::-1].reset_index(drop=True)
    y = np.arange(len(x))
    ax.barh(y + H / 2, x.hemolymph_samples, height=H, color=C_HEMO, edgecolor=SURF, linewidth=1.5)
    ax.barh(y - H / 2, x.tissue_samples, height=H, color=C_TISS, edgecolor=SURF, linewidth=1.5)
    for yi, r in x.iterrows():
        ax.text(r.hemolymph_samples + 0.5, yi + H / 2, str(r.hemolymph_samples), va="center", fontsize=9.5, color=INK2)
        ax.text(r.tissue_samples + 0.5, yi - H / 2, str(r.tissue_samples), va="center", fontsize=9.5, color=INK2)
    ax.set_yticks(y)
    labels = []
    for s, h in zip(x.species, x.habitat):
        name = short(s, g)
        labels.append(name if s[0].isdigit() else f"$\\it{{{name.replace(' ', '~')}}}$" + (f"  ({h})" if h else ""))
    ax.set_yticklabels(labels)
    nh, nt = meta[g]
    ax.set_title(f"$\\it{{{g}}}$", loc="left", fontsize=14, fontweight="bold", pad=22)
    ax.text(0, 1.02, f"genus in {nh} of {N} hemolymph  ·  {nt} of {N} tissue samples",
            transform=ax.transAxes, fontsize=10, color=INK2)
    ax.set_xlim(0, N + 3)
    ax.set_xticks([0, 10, 20, 30, N])
    ax.set_xlabel(f"samples with the species (of {N} per side)", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)

handles = [plt.Rectangle((0, 0), 1, 1, color=C_HEMO), plt.Rectangle((0, 0), 1, 1, color=C_TISS)]
fig.legend(handles, ["Hemolymph (tumor sample)", "Solid tissue (host sample)"],
           loc="upper center", ncol=2, frameon=False, fontsize=12, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=3.0, w_pad=3.0)
for ext in ("png", "svg"):
    fig.savefig(OUT / f"fig_skin_species.{ext}", dpi=200, facecolor=SURF)
print(d.to_string(index=False))
print(meta)
