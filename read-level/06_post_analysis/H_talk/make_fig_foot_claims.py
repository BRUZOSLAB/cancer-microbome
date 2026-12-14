#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_foot_claims.py
# Purpose: healthy foot: one group and one reason for each genus (slide R3).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_foot_claims.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_foot_claims.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_foot_claims.py - healthy foot: one group and one reason for each genus (slide R3).

Same data and order of decisions as contamination_categories.tsv (rules in make_fig_foot_status.py). Each row shows only
what decides its group. foot_status_slide.png keeps the full evidence matrix as a backup.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402

TOP = 25
NAMES = {"Renibacterium-related (not R. salmoninarum)": "Renibacterium sp."}
GROUPS = [("no contamination flag", "No contamination flag", "no test in our data flags them; resident or passing through is still open"),
          ("follows collection batch", "Follows collection batch", "one signal, not separate bacteria; share of samples, 2017–18 → 2019–20"),
          ("looks like contamination", "Looks like contamination", "human-skin species, or the lab run; ρ: share vs microbial DNA"),
          ("origin open", "Origin open", "no decision from these data"),
          ("unconfirmed", "Unconfirmed", "BLAST does not support the name, so no claim")]


def why(r):
    if r.status == "unconfirmed":
        return f"BLAST confirmed {r.n_blast_approved} of {r.n_detected}"
    if r.status == "follows collection batch":
        return f"{r.early_pct:.0f}% → {r.late_pct:.0f}% on the same flowcells"
    if r.status == "looks like contamination":
        rho = f"{r.rho_ge5:.2f}".replace("-", "−")
        return f"{'human-skin species' if r.human_strain else 'follows the run more than the place'}; ρ {rho}"
    if r.status == "origin open":
        return "strains differ by country; varies by run" if r.origin_unknown else "varies by run; mostly Kaiju"
    return "mostly Kaiju" if r.mostly_kaiju else ""


d = pd.read_csv(HERE / "contamination_categories.tsv", sep="\t", keep_default_na=False)
for c in ("rho_ge5", "early_pct", "late_pct"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
for c in ("n_detected", "n_samples", "n_blast_approved"):
    d[c] = d[c].astype(int)
for c in ("human_strain", "origin_unknown", "mostly_kaiju"):
    d[c] = d[c].astype(str) == "True"
t = d.head(TOP).copy()
t["why"] = t.apply(why, axis=1)
rows, y = [], 0
heads = []
for st, label, note in GROUPS:
    g = t[t.status == st].sort_values("n_detected", ascending=False)
    heads.append((y, f"{label} ({len(g)})", note))
    y += 1
    for _, r in g.iterrows():
        rows.append((y, r))
        y += 1
    y += 0.35
H = y
assert sum(len(t[t.status == st]) for st, _, _ in GROUPS) == TOP, "a genus has no group"
fig, (ax, mx) = plt.subplots(1, 2, sharey=True, figsize=(183 * ma.MM, 142 * ma.MM), facecolor=ma.SURFACE, gridspec_kw={"width_ratios": [3, 2.1], "wspace": 0.02})
ma.style_axes(ax)
ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
ax.set_axisbelow(True)
ys = np.array([a for a, _ in rows], float)
tab = pd.DataFrame([r for _, r in rows])
n, k = tab.n_samples.to_numpy(float), tab.n_detected.to_numpy(float)
lo, hi = ma.wilson(k, n)
conf = tab.n_blast_approved.to_numpy(float) / n * 100
ax.barh(ys, conf, height=0.72, color=ma.SERIES[0], linewidth=0, zorder=2)
ax.barh(ys, k / n * 100 - conf, left=conf, height=0.72, color=ma.SERIES[0], alpha=0.28, linewidth=0, zorder=2)
ax.hlines(ys, lo * 100, hi * 100, color=ma.INK, lw=0.6, zorder=3)
ax.set_yticks(ys, [NAMES.get(a, a) for a in tab.taxon_name], fontstyle="italic")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 80)
ax.set_ylim(H - 0.1, -0.8)
ax.set_xlabel(f"Healthy foot samples with the genus detected (%, n = {int(n[0])})")
ax.legend(handles=[Patch(color=ma.SERIES[0], label="confirmed by BLAST"), Patch(color=ma.SERIES[0], alpha=0.28, label="not confirmed by BLAST")],
          frameon=False, loc="lower right", labelcolor=ma.INK2)
mx.set_axis_off()
mx.set_xlim(0, 1)
tr = blended_transform_factory(ax.transAxes, ax.transData)
for yh, label, note in heads:
    ax.text(-0.44, yh, label, transform=tr, fontsize=7.5, fontweight="bold", color=ma.INK, va="center", ha="left", clip_on=False)
    ax.text(0.40, yh, note, transform=tr, fontsize=6, color=ma.INK2, va="center", ha="left", clip_on=False)
for (yi, r) in rows:
    mx.text(0.03, yi, r.why, va="center", ha="left", fontsize=6.3, color=ma.INK)
ma.save(fig, HERE / "figures/foot_claims_slide")
tab.assign(why=tab.why)[["taxon_name", "status", "n_detected", "n_samples", "n_blast_approved", "why"]].to_csv(HERE / "figures/foot_claims_slide.tsv", sep="\t", index=False)
print(tab[["taxon_name", "status", "n_detected", "n_blast_approved", "why"]].to_string(index=False))
