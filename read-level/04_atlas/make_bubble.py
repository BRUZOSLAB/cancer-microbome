#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_bubble.py
# Purpose: Bubble heatmaps of the atlas: prevalence (size) and median relative
#          abundance (color) per tissue and, for foot, per country.
# Inputs:  $ATLAS_DIR/tables/; make_atlas.py (imported for palette, labels and
#          flags).
# Outputs: $ATLAS_DIR/figures/bubble_{tissue,foot}_{genus,species}.{png,svg}.
# Run:     source read-level/config/paths.env && python read-level/04_atlas/make_bubble.py
# Note:    Run after make_atlas.py.
# ------------------------------------------------------------------------------
"""make_bubble.py — bubble heatmaps of the healthy-tissue atlas.

Reads the finished atlas tables (tables/) and writes figures/bubble_*.{svg,png}.
Nothing is recomputed: prevalence and abundance are the atlas's own numbers.

  bubble_tissue_<rank>   taxa x tissue        (all 462 healthy samples)
  bubble_foot_<rank>     taxa x country, foot (north to south; samples from the
                         three batch flowcells left out, see README)

Encoding
  size    prevalence: share of samples in the column where the taxon is detected
          (bubble AREA is proportional to it)
  colour  median relative abundance in the samples where it is detected. Not the
          mean: the mean is prevalence x abundance and would repeat the size.
          Log scale, clipped to 0.1-30% (1st-99th percentile of the atlas).
  grey    haemolymph is whole-genome amplified, so the atlas gives it prevalence
          only; its bubbles carry no abundance colour.
Rows are grouped by bacterial class (NCBI taxonomy), then ordered by prevalence.
Grey taxon name = flagged; * = mostly detected through Kaiju's reads, as in the
other atlas figures.

Run:  python make_bubble.py      (after sourcing config/paths.env)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines
import matplotlib.patches
from matplotlib.colors import LinearSegmentedColormap, LogNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_atlas as ma  # noqa: E402  (palette, rcParams, labels, flags, taxonomy)

TABLES = ma.ATLAS / "tables"
FIGS = ma.ATLAS / "figures"
TISSUES = list(ma.TISSUES.values())
NORTH_TO_SOUTH = ["Norway", "Russia", "Denmark", "Germany", "Netherlands", "Ireland",
                  "United Kingdom", "France", "Spain", "Portugal", "Morocco"]
RA_MIN, RA_MAX = 0.1, 30.0          # % ; colour clipped outside
D_MAX = 9.0                         # bubble diameter (pt) at 100% prevalence
ROW_MM, COL_MM = 3.6, 9.0
CMAP = LinearSegmentedColormap.from_list("seq_blue", ma.SEQ[2:])
NORM = LogNorm(RA_MIN, RA_MAX, clip=True)
NO_ABUNDANCE = ma.MUTED


def taxon_class(tid: int) -> str:
    tx = ma.taxonomy()
    for rank in ("class", "phylum"):
        a = tx.at_rank(str(tid), rank)
        if a:
            return tx.name.get(a, "Unclassified")
    return "Unclassified"


def order_rows(tids, prev: pd.DataFrame) -> list[tuple[str, list[int]]]:
    """Classes in order of their most prevalent member; members by mean prevalence."""
    by_class: dict[str, list[int]] = {}
    for t in tids:
        by_class.setdefault(taxon_class(t), []).append(t)
    score = prev.mean(axis=1)
    groups = [(c, sorted(m, key=lambda t: -score[t])) for c, m in by_class.items()]
    return sorted(groups, key=lambda g: (-score[g[1]].max(), g[0]))


def bubble(prev, ra, col_labels, groups, names, flags, kaiju, grey_cols, note, out: Path, col_mm=COL_MM):
    rows = [t for _, m in groups for t in m]
    ncol = prev.shape[1]
    # layout in mm: names | grid | class labels | legends
    left, grid_w, cls_w, leg_w = 48, col_mm * ncol, 34, 62
    top, grid_h, bottom = 26, ROW_MM * len(rows), 4
    W, H = left + grid_w + cls_w + leg_w, top + grid_h + bottom
    fig = plt.figure(figsize=(W * ma.MM, H * ma.MM), facecolor=ma.SURFACE)
    ax = fig.add_axes([left / W, bottom / H, grid_w / W, grid_h / H])
    ax.set_facecolor(ma.SURFACE)
    y_of = {t: i for i, t in enumerate(rows)}

    for t in rows:
        ax.axhline(y_of[t], color=ma.GRID, linewidth=0.35, zorder=0)
    xs, ys, ss, cs, gx, gy, gs = [], [], [], [], [], [], []
    for j, col in enumerate(prev.columns):
        for t in rows:
            p = prev.at[t, col]
            if not p > 0:
                continue
            s = p * D_MAX ** 2
            if col in grey_cols:
                gx.append(j); gy.append(y_of[t]); gs.append(s)
            else:
                xs.append(j); ys.append(y_of[t]); ss.append(s); cs.append(ra.at[t, col] * 100)
    sc = ax.scatter(xs, ys, s=ss, c=cs, cmap=CMAP, norm=NORM, edgecolors=ma.SURFACE, linewidths=0.3, zorder=3)
    if gx:
        ax.scatter(gx, gy, s=gs, color=NO_ABUNDANCE, edgecolors=ma.SURFACE, linewidths=0.3, zorder=3)

    ax.set_xlim(-0.6, ncol - 0.4)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xticks(range(ncol), col_labels)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)), [names[t] + kaiju.get(t, "") for t in rows], fontstyle="italic")
    ax.tick_params(which="both", length=0, colors=ma.INK2)
    ma.grey_flagged(ax.get_yticklabels(), rows, flags)   # after tick_params, which resets colours
    if ncol > 5:
        plt.setp(ax.get_xticklabels(), rotation=50, ha="left", rotation_mode="anchor")
    for s in ax.spines.values():
        s.set_visible(False)

    # class brackets on the right
    xb = ncol - 0.25
    start = 0
    for cls, members in groups:
        end = start + len(members) - 1
        ax.plot([xb, xb], [start - 0.35, end + 0.35], color=ma.AXIS, linewidth=0.8,
                clip_on=False, solid_capstyle="butt")
        ax.text(xb + 0.15, (start + end) / 2, cls, va="center", ha="left", fontsize=6,
                color=ma.INK2, clip_on=False)
        if start:
            ax.axhline(start - 0.5, color=ma.AXIS, linewidth=0.5, zorder=1)
        start = end + 1

    # legends: size, colour, notes (positions in mm from the top-left of the legend column)
    x0 = (left + grid_w + cls_w) / W
    y_top = (bottom + grid_h) / H

    def fy(mm):
        return y_top - mm / H

    handles = [matplotlib.lines.Line2D([], [], linestyle="none", marker="o", markersize=np.sqrt(v / 100) * D_MAX,
                                       markerfacecolor=ma.MUTED, markeredgecolor="none", label=f"{v}%")
               for v in (10, 25, 50, 100)]
    leg = fig.legend(handles=handles, title="Prevalence", loc="upper left", bbox_to_anchor=(x0, fy(0)),
                     frameon=False, labelcolor=ma.INK2, labelspacing=0.9, borderpad=0, handletextpad=0.8,
                     alignment="left")
    leg.get_title().set_color(ma.INK)
    cax = fig.add_axes([x0 + 1 / W, fy(72), 2.6 / W, 34 / H])
    cb = fig.colorbar(sc, cax=cax, extend="both", extendfrac=0.06)
    cb.set_ticks([0.1, 0.3, 1, 3, 10, 30], labels=["0.1", "0.3", "1", "3", "10", "30"])
    cb.minorticks_off()
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=ma.INK2, length=0)
    fig.text(x0, fy(28), "Median relative abundance\nwhere detected (%)", va="top", ha="left",
             color=ma.INK, fontsize=7)
    notes = ["Grey name: flagged (batch, host noise,", "animal DNA, WGA virus, reagent list,",
             "human-associated, origin or name", "unverified). Dark name: no flag raised."]
    if kaiju:
        notes += ["* Mostly detected through Kaiju's reads", "(protein level)."]
    notes += note
    fig.text(x0, fy(80), "\n".join(notes), va="top", ha="left", fontsize=5.8, color=ma.INK2, linespacing=1.35)
    ma.save(fig, out)


def atlas_tables(rank):
    a = pd.read_csv(TABLES / f"atlas_{rank}.tsv", sep="\t")
    md = pd.read_csv(TABLES / "samples.tsv", sep="\t")
    first = a.drop_duplicates("taxon_id").set_index("taxon_id")
    return a, md, first.taxon_name.to_dict(), first["flags"].fillna("").to_dict(), ma.kaiju_marks(a)


def tissue_figure(rank, per_tissue=12, min_samples=2):
    a, md, names, flags, kaiju = atlas_tables(rank)
    pick = set()
    for t in TISSUES:
        pick.update(a[(a.tissue == t) & (a.n_detected >= min_samples)].head(per_tissue).taxon_id)
    prev = a.pivot_table(index="taxon_id", columns="tissue", values="prevalence").reindex(columns=TISSUES).fillna(0)
    ra = a.pivot_table(index="taxon_id", columns="tissue", values="median_rel_abundance_when_detected").reindex(columns=TISSUES)
    groups = order_rows(sorted(pick), prev.loc[sorted(pick)])
    labels = ma.tissue_labels(md)
    note = ["Grey bubble: haemolymph is whole-genome", "amplified; prevalence only, no abundance."]
    bubble(prev, ra, [labels[t] for t in TISSUES], groups, names, flags, kaiju,
           grey_cols=set(ma.ABUNDANCE_NOT_SHOWN), note=note, out=FIGS / f"bubble_tissue_{rank}", col_mm=19)
    return sum(len(m) for _, m in groups)


def foot_figure(rank, top=30, min_samples=5):
    a, md, names, flags, kaiju = atlas_tables(rank)
    d = pd.read_csv(TABLES / f"detections_{rank}_long.tsv", sep="\t")
    foot = md[(md.tissue == "foot") & ~md.flowcell.isin(ma.BATCH_FLOWCELLS)]
    n_batch = int(((md.tissue == "foot") & md.flowcell.isin(ma.BATCH_FLOWCELLS)).sum())
    countries = [c for c in NORTH_TO_SOUTH if c in set(foot.country_name)] + \
                sorted(set(foot.country_name) - set(NORTH_TO_SOUTH))
    n = foot.groupby("country_name").size()
    det = d[d.detected & d.sample_code.isin(foot.sample_code)].merge(
        foot[["sample_code", "country_name"]], on="sample_code")
    g = det.groupby(["taxon_id", "country_name"]).agg(k=("sample_code", "size"),
                                                       med=("merged_rel_abundance", "median")).reset_index()
    g["prev"] = g.k / g.country_name.map(n)
    prev = g.pivot(index="taxon_id", columns="country_name", values="prev").reindex(columns=countries).fillna(0)
    ra = g.pivot(index="taxon_id", columns="country_name", values="med").reindex(columns=countries)
    overall = det.groupby("taxon_id").size().sort_values(ascending=False)
    pick = overall[overall >= min_samples].head(top).index
    groups = order_rows(list(pick), prev.loc[pick])
    labels = [f"{c} ({n[c]})" for c in countries]
    note = [f"Foot, {len(foot)} samples; n per country in", "brackets. Countries north to south.",
            f"{n_batch} foot samples from the three batch", "flowcells are left out (see README)."]
    bubble(prev, ra, labels, groups, names, flags, kaiju, grey_cols=set(), note=note,
           out=FIGS / f"bubble_foot_{rank}")
    return sum(len(m) for _, m in groups), len(foot), n_batch


if __name__ == "__main__":
    for rank in ("genus", "species"):
        r1 = tissue_figure(rank)
        r2, nf, nb = foot_figure(rank)
        print(f"{rank}: tissue figure {r1} taxa; foot figure {r2} taxa, {nf} samples ({nb} batch left out)")
