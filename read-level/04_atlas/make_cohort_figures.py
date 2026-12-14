#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_cohort_figures.py
# Purpose: Slide figures of the full 563-sample cohort: tissue, DNA preparation
#          and sequencing depth per group.
# Inputs:  results/09_tables/sample_metadata.tsv;
#          results/01_trimmed/*.fastp.json; manifests/skipped_bam_only.tsv;
#          fastq_from_bam/*.idxstats; presentation/ena_bam_run_counts.tsv.
# Outputs: $ATLAS_DIR/presentation/cohort_overview.{png,svg},
#          cohort_depth.{png,svg}, cohort_samples.tsv.
# Run:     source read-level/config/paths.env && python read-level/04_atlas/make_cohort_figures.py
# ------------------------------------------------------------------------------
"""make_cohort_figures.py — the 563-sample cohort, as slide figures.

Output (atlas/presentation/):
  cohort_overview.{png,svg}   tissue, DNA preparation and sequencing depth per sample group
  cohort_depth.{png,svg}      sequencing depth per sample, by group
  cohort_samples.tsv          the numbers behind both

Sample metadata: results/09_tables/sample_metadata.tsv (ENA plus the provider's
corrections of 2026-10-13). Depth = bases sequenced per sample, measured:
  FASTQ runs     fastp report of the raw reads (results/01_trimmed)
  BAM-only runs  ENA's base count where ENA has one (ena_bam_run_counts.tsv; only
                 PACE17_427F), else the BAM index (fastq_from_bam/*.idxstats:
                 mapped + unmapped records x read length; 3% above ENA's count on
                 PACE17_427F, because the index also counts secondary alignments)

Run:  python make_cohort_figures.py      (after sourcing config/paths.env)
"""
from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ATLAS = Path(os.environ.get("ATLAS_DIR", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data/atlas"))
ROOT = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
OUT = ATLAS / "presentation"
INK, INK2, GRID, AXIS = "#0b0b0b", "#52514e", "#e1e0d9", "#c3c2b7"

GROUPS = [("tumor", "Tumor"), ("matched host", "Matched host"),
          ("unmatched host", "Unmatched host"), ("healthy", "Healthy")]
TISSUE = [("haemolymph", "Hemolymph", "#1baf7a"), ("foot", "Foot", "#2a78d6"),
          ("mantle", "Mantle", "#eb6834"), ("adductor muscle", "Adductor muscle", "#eda100"),
          ("none", "Unlabeled", "#898781")]
PREP = [("native", "Native DNA", "#4a3aa7"), ("wga", "Whole-genome amplified", "#e87ba4")]
DEPTH = [("<25", "< 25 Gb", "#cde2fb"), ("25-50", "25–50 Gb", "#6da7ec"),
         ("50-100", "50–100 Gb", "#256abf"), (">=100", "≥ 100 Gb", "#0d366b")]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 14, "axes.titlesize": 18, "axes.labelsize": 14,
    "xtick.labelsize": 12, "ytick.labelsize": 14, "legend.fontsize": 12.5, "svg.fonttype": "none",
})


def sample_table() -> pd.DataFrame:
    m = pd.read_csv(ROOT / "results" / "09_tables" / "sample_metadata.tsv", sep="\t")
    bam = set(pd.read_csv(ROOT / "manifests" / "skipped_bam_only.tsv", sep="\t").sample_code)
    ena = pd.read_csv(OUT / "ena_bam_run_counts.tsv", sep="\t").set_index("sample_code")
    gb, src = [], []
    for s in m.sample_code:
        if s in bam and ena.at[s, "base_count"] > 0:
            gb.append(ena.at[s, "base_count"] / 1e9); src.append("ENA run count")
        elif s in bam:
            ix = pd.read_csv(ROOT / "fastq_from_bam" / f"{s}.idxstats", sep="\t", header=None)
            with gzip.open(ROOT / "fastq_from_bam" / f"{s}_1.fastq.gz", "rt") as fh:
                rl = np.mean([len(x.strip()) for i, x in zip(range(8000), fh) if i % 4 == 1])
            gb.append((ix[2].sum() + ix[3].sum()) * rl / 1e9); src.append("BAM index")
        else:
            j = json.load(open(ROOT / "results" / "01_trimmed" / f"{s}.fastp.json"))
            gb.append(j["summary"]["before_filtering"]["total_bases"] / 1e9); src.append("fastp, raw reads")
    m["sequenced_gb"], m["depth_source"] = gb, src
    m["depth_class"] = pd.cut(m.sequenced_gb, [0, 25, 50, 100, np.inf], right=False,
                              labels=[k for k, _, _ in DEPTH]).astype(str)
    return m[["sample_code", "run_accession", "disease_status", "tissue_name", "dna_prep", "country_name",
              "sequenced_gb", "depth_class", "depth_source", "nonhost_pairs"]]


def stacked(ax, d, col, cats, title):
    for r, (g, _) in enumerate(GROUPS):
        sub = d[d.disease_status == g]
        n = len(sub)
        left, small = 0.0, []
        for key, _, colour in cats:
            k = int((sub[col] == key).sum())
            if not k:
                continue
            w = 100 * k / n
            ax.barh(r, w, left=left, height=0.5, color=colour, edgecolor="white", linewidth=1.5)
            if w >= 9:
                dark = colour in ("#0d366b", "#256abf", "#4a3aa7", "#2a78d6", "#1baf7a", "#898781")
                ax.text(left + w / 2, r, str(k), ha="center", va="center", fontsize=13,
                        color="white" if dark else INK, fontweight="bold")
            else:
                small.append((left + w / 2, k))
            left += w
        # narrow segments: count above the bar, spread at least 6 units apart, kept inside 0-100
        xs = [x for x, _ in small]
        for i in range(1, len(xs)):
            xs[i] = max(xs[i], xs[i - 1] + 6)
        shift = max(0.0, (xs[-1] + 1.5 - 100) if xs else 0.0)
        xs = [max(1.5, x - shift) for x in xs]
        for i in range(len(xs) - 2, -1, -1):
            xs[i] = min(xs[i], xs[i + 1] - 6)
        for (x, k), tx in zip(small, xs):
            ax.annotate(str(k), (x, r - 0.26), xytext=(tx, r - 0.5), ha="center", va="bottom",
                        fontsize=12.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8,
                                                                  shrinkA=1, shrinkB=0))
    ax.set_xlim(0, 100)
    ax.set_ylim(len(GROUPS) - 0.55, -0.95)
    ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    ax.set_title(title, color=INK, pad=10)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(colors=INK2, length=0)
    leg = ax.legend(handles=[Patch(color=c, label=l) for k, l, c in cats if (d[col] == k).any()],
                    loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, frameon=False,
                    labelcolor=INK2, handlelength=1.1, columnspacing=1.2)
    return leg


def overview(d):
    fig, axes = plt.subplots(1, 3, figsize=(15, 6.0), facecolor="white", sharey=True,
                             gridspec_kw={"wspace": 0.12})
    stacked(axes[0], d, "tissue_name", TISSUE, "Tissue")
    stacked(axes[1], d, "dna_prep", PREP, "DNA preparation")
    stacked(axes[2], d, "depth_class", DEPTH, "Sequencing depth")
    n = d.disease_status.value_counts()
    axes[0].set_yticks(range(len(GROUPS)), [f"{lab}\n(n = {n.get(g, 0)})" for g, lab in GROUPS], color=INK)
    fig.subplots_adjust(left=0.1, right=0.975, top=0.9, bottom=0.25)
    save(fig, "cohort_overview")


def depth_strip(d):
    rng = np.random.default_rng(11)
    cap = 200
    fig, ax = plt.subplots(figsize=(11, 6.0), facecolor="white")
    for i, (g, _) in enumerate(GROUPS):
        sub = d[d.disease_status == g]
        x = i + rng.uniform(-0.3, 0.3, len(sub)) * (len(sub) > 1)
        for key, label, colour in PREP:
            sel = (sub.dna_prep == key).values
            size = 26 if len(sub) > 100 else 60
            ax.scatter(x[sel], np.minimum(sub.sequenced_gb.values[sel], cap), s=size, color=colour,
                       alpha=0.6 if len(sub) > 100 else 0.85, linewidths=0, zorder=3,
                       label=label if i == 0 else None)
        if len(sub) < 3:
            continue
        med = sub.sequenced_gb.median()
        ax.plot([i - 0.38, i + 0.38], [med, med], color=INK, linewidth=2.4, zorder=5)
        ax.annotate(f"{med:.0f} Gb", (i + 0.4, med), xytext=(4, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=13, color=INK, fontweight="bold", zorder=6)
    n = d.disease_status.value_counts()
    ax.set_xticks(range(len(GROUPS)), [f"{lab}\n(n = {n.get(g, 0)})" for g, lab in GROUPS], color=INK)
    ax.set_xlim(-0.6, len(GROUPS) - 0.25)
    ax.set_ylim(0, cap)
    ax.set_ylabel("Gigabases sequenced per sample", color=INK2)
    ax.set_title("Sequencing depth", loc="left", color=INK, pad=12)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, length=0)
    handles = [plt.Line2D([], [], linestyle="none", marker="o", markersize=9, color=c, label=l)
               for _, l, c in PREP]
    handles.append(plt.Line2D([], [], color=INK, linewidth=2.4, label="Median"))
    ax.legend(handles=handles, loc="lower right", frameon=False, labelcolor=INK2, ncol=3,
              bbox_to_anchor=(1.0, 1.0), borderaxespad=0.3)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.88, bottom=0.17)
    save(fig, "cohort_depth")


def save(fig, stem):
    for ext, kw in (("png", {"dpi": 300}), ("svg", {})):
        fig.savefig(OUT / f"{stem}.{ext}", facecolor="white", **kw)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    d = sample_table()
    d.to_csv(OUT / "cohort_samples.tsv", sep="\t", index=False, float_format="%.4g")
    overview(d)
    depth_strip(d)
    for col in ("tissue_name", "dna_prep", "depth_class"):
        print(pd.crosstab(d.disease_status, d[col]).to_string(), "\n")
    print(d.groupby("disease_status").sequenced_gb.median().round(1).to_dict(),
          "max", round(d.sequenced_gb.max(), 1))


if __name__ == "__main__":
    main()
