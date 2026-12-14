#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 05_figure.py
# Purpose: one figure for T2 (+ the Kaiju row of T9).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && python scripts/05_figure.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/05_figure.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""05_figure.py — one figure for T2 (+ the Kaiju row of T9).

A  False-detection prevalence in healthy foot (n = 438, the atlas's own unit), atlas
   v5 rule, Kraken2 confidence 0.05, real denominators: each genus the pure-cockle
   control ever 'detects', under the worst-case and the marker-calibrated host burden,
   beside the genus's real atlas prevalence in foot.
B  Probability that one pseudo-sample shows >= 1 false detection (Kraken2 rule,
   escaped reads, confidence 0.05 and 0.1) against host reads H, for several
   genus-resolved denominators N; ticks mark the cohort's H under both burdens.
Writes figures/pure_cockle_atlas_control.{png,pdf}
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

T, Fd = f"{C.B}/tables", f"{C.B}/figures"
SURFACE = "#fcfcfb"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.facecolor": SURFACE, "figure.facecolor": SURFACE,
                     "font.family": "DejaVu Sans"})

d = pd.read_csv(f"{T}/pure_cockle_atlas_control.tsv", sep="\t", dtype={"taxid": str})
g = pd.read_csv(f"{T}/false_detection_grid.tsv", sep="\t")
den = pd.read_csv(f"{T}/sample_denominators.tsv", sep="\t")
cal = json.load(open(f"{T}/host_burden_calibration.json"))

fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 6.4), gridspec_kw=dict(width_ratios=[1.15, 1]))

# ---- A
sel = d[(d.group == "foot") & (d.denominator == "real") & (d.rule == "atlas_v5") & (d.confidence == 0.05)
        & (d.genus != "ANY")]
designs = [("matched_worstcase", "worst case: every refined read is host"),
           ("matched_calibrated", f"calibrated: {100 * cal['f_used']:.1f}% of refined reads are host")]
inputs = [("escaped", "real escaped reads", "o"), ("frags", "assembly fragments", "s"), ("sim", "simulated reads", "^")]
top = (sel[sel.design == "matched_worstcase"].groupby("genus").mean_prevalence_pct.max()
       .sort_values(ascending=False).head(14))
genera = list(top.index)[::-1]
y = np.arange(len(genera))
for j, (des, lab) in enumerate(designs):
    for k, (inp, ilab, mk) in enumerate(inputs):
        s = sel[(sel.design == des) & (sel.input == inp)].set_index("genus").mean_prevalence_pct
        v = np.array([s.get(gn, 0.0) for gn in genera])
        off = (k - 1) * 0.22
        a.scatter(v, y + off, s=26, marker=mk, color=SERIES[j], edgecolor=SURFACE, linewidth=0.8, zorder=3,
                  label=f"{lab} | {ilab}" if True else None)
obs = sel.drop_duplicates("genus").set_index("genus").atlas_prevalence_pct
for i, gn in enumerate(genera):
    v = obs.get(gn)
    v = 0.0 if v is None or pd.isna(v) else v
    a.plot([v, v], [i - 0.38, i + 0.38], color=INK, lw=2, zorder=4)
a.plot([], [], color=INK, lw=2, label="real atlas prevalence in foot (v5)")
a.set_yticks(y)
a.set_yticklabels(genera, fontstyle="italic")
a.set_xscale("symlog", linthresh=1)
a.set_xlim(-0.1, 100)
a.set_xticks([0, 1, 10, 100])
a.set_xticklabels(["0", "1", "10", "100"])
a.grid(axis="x", color=GRID, lw=0.6)
a.set_axisbelow(True)
a.set_xlabel("foot samples with a false detection (%, n = 438)")
a.set_title("A  Pure-cockle control through the atlas rule (v5, conf 0.05)", loc="left", color=INK, fontsize=10)
for sp in ("top", "right"):
    a.spines[sp].set_visible(False)
a.legend(fontsize=6.8, frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=2)

# ---- B
gg = g[(g.input == "escaped") & (g.rule == "kraken2")]
for i, N in enumerate([100, 1000, 10000, 100000]):
    for conf, ls in ((0.05, "-"), (0.1, ":")):
        x = gg[(gg.confidence == conf) & (gg.N_real == N)].sort_values("H")
        b.plot(x.H, 100 * x.p_any_false_detection, ls=ls, lw=2, color=SERIES[i],
               label=f"N = {N:,}" if conf == 0.05 else None)
b.plot([], [], ls=":", lw=2, color=MUTED, label="dotted: confidence 0.1")
H = den[den.disease_status == "healthy"].pairs_after_host_v2
for q, lab in ((np.median(H), "median H, worst case"), (np.median(H) * cal["f_used"], "median H, calibrated")):
    b.axvline(q, color=MUTED, lw=1, ls="--")
    b.text(q * 1.08, 96, lab, rotation=90, va="top", fontsize=7, color=INK2)
b.set_xscale("log")
b.set_ylim(0, 100)
b.set_xlabel("host reads in the sample, H (escaped-cockle-like pairs)")
b.set_ylabel("P(>= 1 false genus detection) (%)")
b.grid(color=GRID, lw=0.6)
b.set_axisbelow(True)
for sp in ("top", "right"):
    b.spines[sp].set_visible(False)
b.set_title("B  Kraken2 rule: false detections vs host reads and N", loc="left", color=INK, fontsize=10)
b.legend(fontsize=7, frameon=False, loc="center left", title="genus-resolved reads", title_fontsize=7)
fig.tight_layout()
os.makedirs(Fd, exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(f"{Fd}/pure_cockle_atlas_control.{ext}", dpi=200)
print("written")
