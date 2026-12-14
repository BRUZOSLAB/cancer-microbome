#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_depth.py
# Purpose: Slide figure of sequencing depth and non-host read pairs for the
#          atlas samples.
# Inputs:  $ATLAS_DIR/tables/samples.tsv; results/01_trimmed/*.fastp.json;
#          manifests/skipped_bam_only.tsv; fastq_from_bam/*.idxstats; ENA
#          counts (in the script).
# Outputs: $ATLAS_DIR/presentation/sequencing_depth.{png,svg,tsv}.
# Run:     source read-level/config/paths.env && python read-level/04_atlas/make_depth.py
# ------------------------------------------------------------------------------
"""make_depth.py — sequencing depth of the atlas samples, as a slide figure.

Output (atlas/presentation/, which make_atlas.py does not touch):
  sequencing_depth.tsv          one row per atlas sample
  sequencing_depth.{png,svg}    16:9 slide figure, large fonts

Depth per sample
  FASTQ runs     raw bases and pairs from the first fastp report (before filtering)
  BAM-only runs  ENA's own read and base count (filereport API, queried 2026-10-14).
                 ENA never counted ERR10682380 (ENCE16_BNg14, 0 reads listed), so that
                 one comes from its BAM index: mapped + unmapped records x read length.
                 The index also counts secondary/supplementary records; on PACE17_427F,
                 where ENA has the exact count, the index ran 3% high.
Non-host pairs are the atlas's own column (refined reads after cockle and human removal).

Run:  python make_depth.py      (after sourcing config/paths.env)
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt

ATLAS = Path(os.environ.get("ATLAS_DIR", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data/atlas"))
ROOT = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
OUT = ATLAS / "presentation"
ENA_COUNTS = {  # BAM-only runs: (reads, bases) from ENA; read_count counts both mates
    "PACE17_427F": (137343442, 20601516300),   # ERR10694395
}
GROUPS = [  # tissue, label, colour
    ("foot", "Foot", "#2a78d6"),
    ("mantle", "Mantle", "#eb6834"),
    ("haemolymph", "Haemolymph", "#1baf7a"),
    ("unassigned", "Unassigned", "#898781"),
]
INK, INK2, GRID, AXIS = "#0b0b0b", "#52514e", "#e1e0d9", "#c3c2b7"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 15, "axes.titlesize": 19, "axes.labelsize": 16,
    "xtick.labelsize": 15, "ytick.labelsize": 14, "svg.fonttype": "none",
})


def depth_table() -> pd.DataFrame:
    md = pd.read_csv(ATLAS / "tables" / "samples.tsv", sep="\t")
    bam = set(pd.read_csv(ROOT / "manifests" / "skipped_bam_only.tsv", sep="\t").sample_code)
    rows = []
    for s in md.sample_code:
        if s in ENA_COUNTS:
            reads, bases = ENA_COUNTS[s]
            rows.append((s, reads // 2, bases, "ENA run count"))
        elif s in bam:
            ix = pd.read_csv(ROOT / "fastq_from_bam" / f"{s}.idxstats", sep="\t", header=None)
            reads = int(ix[2].sum() + ix[3].sum())
            with __import__("gzip").open(ROOT / "fastq_from_bam" / f"{s}_1.fastq.gz", "rt") as fh:
                lens = [len(line.strip()) for i, line in zip(range(40000), fh) if i % 4 == 1]
            rows.append((s, reads // 2, reads * float(np.mean(lens)), "BAM index (estimate)"))
        else:
            j = json.load(open(ROOT / "results" / "01_trimmed" / f"{s}.fastp.json"))["summary"]["before_filtering"]
            rows.append((s, j["total_reads"] // 2, j["total_bases"], "fastp, raw reads"))
    d = pd.DataFrame(rows, columns=["sample_code", "raw_read_pairs", "raw_bases", "depth_source"])
    d["raw_gb"] = d.raw_bases / 1e9
    d = md[["sample_code", "tissue", "dna_prep", "country_name", "flowcell", "nonhost_pairs"]].merge(d, on="sample_code")
    d["nonhost_share_pct"] = 100 * d.nonhost_pairs / d.raw_read_pairs
    return d


def strip(ax, d, col, rng, cap=None, mark_estimates=False):
    for i, (t, _, colour) in enumerate(GROUPS):
        v = d.loc[d.tissue == t, col].values
        est = d.loc[d.tissue == t, "depth_source"].str.startswith("BAM").values & mark_estimates
        if cap is not None and (v > cap).any():
            for val in v[v > cap]:
                ax.annotate(f"≈ {round(val, -1):.0f} Gb\n1 very deep run;\nfrom BAM index", (i, cap * 0.97), xytext=(i, cap * 0.80),
                            ha="center", va="top", fontsize=12.5, color=INK2,
                            arrowprops=dict(arrowstyle="-|>", color=colour, lw=1.6))
            keep = v <= cap
            v, est = v[keep], est[keep]
        x = i + rng.uniform(-0.28, 0.28, len(v)) * (1 if len(v) > 1 else 0)
        size, alpha = (14, 0.55) if len(v) > 50 else (60, 0.9)
        ax.scatter(x[~est], v[~est], s=size, color=colour, alpha=alpha, linewidths=0, zorder=3)
        if est.any():
            ax.scatter(x[est], v[est], s=size * 2.5, facecolors="white", edgecolors=colour, linewidths=1.6, zorder=4)
        if len(v) > 1:
            med = np.median(v)
            ax.plot([i - 0.36, i + 0.36], [med, med], color=INK, linewidth=2.2, zorder=5)
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, length=0)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def labels(d):
    out = []
    for t, name, _ in GROUPS:
        g = d[d.tissue == t]
        prep = "WGA" if (g.dna_prep == "wga").all() else "native DNA"
        out.append(f"{name}\nn = {len(g)}\n{prep}")
    return out


def main():
    OUT.mkdir(exist_ok=True)
    d = depth_table()
    d.sort_values(["tissue", "sample_code"]).to_csv(OUT / "sequencing_depth.tsv", sep="\t", index=False,
                                                   float_format="%.4g")
    rng = np.random.default_rng(11)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.33, 6.4), facecolor="white",
                                 gridspec_kw={"wspace": 0.28})
    strip(a1, d, "raw_gb", rng, cap=85, mark_estimates=True)
    a1.set_ylim(0, 85)
    a1.set_ylabel("Gigabases sequenced per sample")
    a1.set_title("Sequencing depth", loc="left", color=INK, pad=14)
    a1.set_xticklabels(labels(d), color=INK2)

    strip(a2, d, "nonhost_pairs", rng)
    a2.set_yscale("log")
    a2.yaxis.set_major_formatter(mt.FuncFormatter(
        lambda v, _: f"{v / 1e6:g} M" if v >= 1e6 else f"{v / 1e3:g} k"))
    a2.set_ylabel("Read pairs left (log scale)")
    a2.set_title("Left after removing cockle and human DNA", loc="left", color=INK, pad=14)
    a2.set_xticklabels(labels(d), color=INK2)

    for ax, col, fmt in ((a1, "raw_gb", lambda v: f"{v:.0f} Gb"),
                         (a2, "nonhost_pairs", lambda v: f"{v / 1e3:.0f} k")):
        for i, (t, _, _) in enumerate(GROUPS):
            v = d.loc[d.tissue == t, col]
            if len(v) > 1:
                ax.annotate(fmt(v.median()), (i, v.max() if len(v) < 50 else np.percentile(v, 99.5)),
                            xytext=(0, 8), textcoords="offset points", va="bottom", ha="center",
                            fontsize=14, color=INK, fontweight="bold")
    share = d.nonhost_share_pct.median()
    fig.text(0.125, 0.005,
             f"Black bar: median, its value in bold above each group. Arrow: ENCE16_BNg14 (Noia, 2016); ENA holds it only as BAM\n"
             f"and lists no read count, so its depth is counted from the BAM index. All {len(d)} healthy atlas samples, "
             f"NovaSeq 6000, 2 × 150 bp.\nMedian {share:.1f}% of read pairs remain after host removal.",
             ha="left", va="bottom", fontsize=11.5, color=INK2)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.88, bottom=0.27)
    for ext, kw in (("png", {"dpi": 300}), ("svg", {})):
        fig.savefig(OUT / f"sequencing_depth.{ext}", facecolor="white", **kw)
    plt.close(fig)
    print(d.groupby("tissue").agg(n=("sample_code", "size"), gb_median=("raw_gb", "median"),
                                  gb_min=("raw_gb", "min"), gb_max=("raw_gb", "max"),
                                  nonhost_median=("nonhost_pairs", "median"),
                                  nonhost_pct=("nonhost_share_pct", "median")).round(2).to_string())


if __name__ == "__main__":
    main()
