#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_dilution_slide.py
# Purpose: two-panel dilution figure for the talk (slide R4), plus a check of
#          how much slope low read counts can create on their own.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_dilution_slide.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_dilution_slide.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_dilution_slide.py - two-panel dilution figure for the talk (slide R4), plus a check of how
much slope low read counts can create on their own.

Healthy foot libraries only (438, all native). Tumour and host libraries have about 20 times fewer raw
pairs than healthy ones, so reads per sequenced pair are not comparable across them and a pooled plot
mixes tissue with dataset. Each dot is one sample; x = microbial reads per million sequenced pairs,
y = the genus' share of the sample's microbial reads. Rho is computed on samples with >= 5 reads, and
the samples below that are drawn in grey. decontam p-values are deliberately not shown: without blanks
the test has low power here (C_contam_misassign/REPORT.md).

Low-count null: a genus' observed shares are shuffled across samples, so share has no real link to
load, then reads are drawn again at each sample's own depth and the same filter is applied. The
resulting rho is what sampling and the read filter produce alone.

Inputs: C_contam_misassign/tables/genus_counts_long.tsv, samples_all.tsv.
Outputs: figures/dilution_slide.{png,svg}, figures/dilution_low_count_check.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
C = HERE.parent / "C_contam_misassign"
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.path.insert(0, str(C / "scripts"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette, rcParams, save)
import stats_np as S  # noqa: E402

MIN_READS = 5
PANELS = ["Cutibacterium", "Vibrio"]
MARINE = ["Vibrio", "Endozoicomonas", "Shewanella", "Pseudoalteromonas", "Tenacibaculum"]
OPEN = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter"]
B = 2000
rng = np.random.default_rng(20261031)

v = pd.read_csv(C / "tables/t4_verdicts.tsv", sep="\t", keep_default_na=False)
v = v[v.contamination_risk.isin(["high", "moderate"])]
TAGS = dict(zip(v.taxon, v.evidence_tags))
CHECK = list(TAGS) + MARINE + OPEN
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t")
s = s[(s.tissue == "healthy_foot") & (s.N_merged > 0)].set_index("sample_code")
N = s.N_merged.to_numpy(int)
load = pd.read_csv(HERE / "library_totals.tsv", sep="\t").set_index("sample_code").load_true.reindex(s.index).to_numpy(float)  # raw_pairs counts unmapped reads only for BAM libraries


def counts(name):
    x = g[g.taxon_name == name].set_index("sample_code").merged_reads
    return x.reindex(s.index).fillna(0).to_numpy(int)


def rho(reads, min_reads):
    keep = reads >= min_reads
    if keep.sum() < 5:
        return np.nan, int(keep.sum())
    return S.spearman(np.log(reads[keep] / N[keep]), np.log(load[keep]))[0], int(keep.sum())


rows = []
for name in CHECK:
    r = counts(name)
    obs1, n1 = rho(r, 1)
    obs5, n5 = rho(r, MIN_READS)
    share = r / N
    null1, null5 = np.empty(B), np.empty(B)
    for b in range(B):
        y = rng.binomial(N, rng.permutation(share))
        null1[b], null5[b] = rho(y, 1)[0], rho(y, MIN_READS)[0]
    lo5 = np.nanquantile(null5, .025) if np.isfinite(null5).any() else np.nan
    rows.append(dict(genus=name, evidence_tags=TAGS.get(name, "marine" if name in MARINE else "reagent_list"), rho_ge1=obs1, n_ge1=n1,
                     null_ge1_mean=np.nanmean(null1), null_ge1_lo=np.nanquantile(null1, .025),
                     null_ge1_hi=np.nanquantile(null1, .975), rho_ge5=obs5, n_ge5=n5,
                     null_ge5_mean=np.nanmean(null5) if np.isfinite(null5).any() else np.nan,
                     null_ge5_lo=lo5, null_ge5_hi=np.nanquantile(null5, .975) if np.isfinite(null5).any() else np.nan,
                     beyond_null=bool(obs5 < lo5)))
tab = pd.DataFrame(rows)
out = HERE / "figures"
tab.to_csv(out / "dilution_low_count_check.tsv", sep="\t", index=False, float_format="%.3f")
print(tab.round(2).to_string(index=False))

fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(150 * ma.MM, 72 * ma.MM), facecolor=ma.SURFACE,
                         gridspec_kw={"wspace": 0.08})
for ax, name in zip(axes, PANELS):
    ma.style_axes(ax)
    ax.grid(True, color=ma.GRID, linewidth=0.4)
    ax.set_axisbelow(True)
    r = counts(name)
    hi, lo = r >= MIN_READS, (r > 0) & (r < MIN_READS)
    ax.scatter(load[lo], r[lo] / N[lo] * 100, s=3, color=ma.MUTED, alpha=0.35, linewidths=0, zorder=2)
    ax.scatter(load[hi], r[hi] / N[hi] * 100, s=5, color=ma.SERIES[0], alpha=0.6, linewidths=0, zorder=3)
    cst = np.exp(np.mean(np.log(r[hi] / N[hi] * 100) + np.log(load[hi])))
    xs = np.logspace(0, 5.5, 50)
    ax.plot(xs, cst / xs, color=ma.INK, lw=0.9, ls=(0, (4, 2)), zorder=4)
    row = tab[tab.genus == name].iloc[0]
    ax.set_title(name, fontstyle="italic", color=ma.INK, fontsize=8, loc="left")
    ax.set_title(f"ρ = {row.rho_ge5:.2f}  (n = {int(row.n_ge5)})".replace("-", "−"), color=ma.INK2, fontsize=7,
                 loc="right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, 3e5)
    ax.set_ylim(3e-4, 120)
    ax.set_xlabel("Microbial reads per million sequenced pairs")
axes[0].set_ylabel("Share of the sample's microbial reads (%)")
axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=ma.SERIES[0], markeredgewidth=0, markersize=4,
                  label=f"healthy foot sample, ≥ {MIN_READS} reads"),
           Line2D([0], [0], marker="o", color="none", markerfacecolor=ma.MUTED, markeredgewidth=0, markersize=4,
                  label=f"< {MIN_READS} reads (not in ρ)"),
           Line2D([0], [0], color=ma.INK, lw=0.9, ls=(0, (4, 2)), label="expected from a fixed amount of DNA")]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, labelcolor=ma.INK2,
           bbox_to_anchor=(0.5, -0.1))
ma.save(fig, out / "dilution_slide")
