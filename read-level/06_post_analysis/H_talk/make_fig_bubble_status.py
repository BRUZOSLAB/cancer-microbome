#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_bubble_status.py
# Purpose: bubble maps for the slides: genera x country (foot) and genera x
#          tissue.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_bubble_status.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_bubble_status.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_bubble_status.py - bubble maps for the slides: genera x country (foot) and genera x tissue.

Prevalence and abundance are the atlas's own numbers, computed as in atlas/make_bubble.py. What changes: the
grey names and the Kaiju star are replaced by one status per genus (make_fig_foot_status.py), and
the one-sample Unassigned column is dropped from the tissue map. Every plotted cell is written to a .tsv.
Tissue map only (audit 2026-11-04): hemolymph rows need >= 3 of 6 detections, so no row is chosen by a tie
broken on WGA abundance; a genus in >= 50% of foot samples on the batch flowcells and < 10% of foot elsewhere
is labeled "follows batch flowcells" unless its foot status is already "looks like contamination"; a genus
flagged only as a circular ssDNA virus (wga_ssdna_virus) is labeled "favored by WGA".
  size    prevalence (bubble area)
  colour  median relative abundance where detected, log scale, clipped to 0.1-30%
Outputs: figures/bubble_country_status.*, figures/bubble_tissue_status.* and their .tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402
import make_bubble as mb  # noqa: E402

NAMES = {"Renibacterium-related (not R. salmoninarum)": "Renibacterium sp."}
# Row labels that mix a Latin name with plain words: only the Latin name is italic (mathtext, same font).
MIXED = {"Moraxella (incl. Faucicola)": r"$\it{Moraxella}$ (incl. $\it{Faucicola}$)",
         "Arcobacteraceae": r"$\it{Arcobacteraceae}$ (family)",
         "Renibacterium sp.": r"$\it{Renibacterium}$ sp."}
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans", "mathtext.it": "Nimbus Sans:italic"})
cat = pd.read_csv(HERE / "contamination_categories.tsv", sep="\t", keep_default_na=False).set_index("taxon_id")
flagged = pd.read_csv(HERE.parent / "C_contam_misassign/atlas_genus_flagged.tsv", sep="\t", keep_default_na=False)
a, md, names, _, _ = mb.atlas_tables("genus")
TISSUES = [t for t in mb.TISSUES if t != "unassigned"]


def label(t):
    if t in cat.index:
        return cat.at[t, "status"]
    f = flagged[flagged.taxon_id == t]["flags"].iloc[0]
    if f == "wga_ssdna_virus":   # phi29 WGA copies circular ssDNA viruses far more than anything else
        return "favored by WGA"
    return "origin open" if f else "no contamination flag"


def draw(prev, ra, col_labels, groups, grey_cols, notes, out, col_mm, status=label):
    rows = [t for _, m in groups for t in m]
    ncol = prev.shape[1]
    left, grid_w, st_w, cls_w = 46, col_mm * ncol, 36, 30
    top, grid_h, leg_h = 26, mb.ROW_MM * len(rows), 33
    W, H = left + grid_w + st_w + cls_w, top + grid_h + leg_h
    fig = plt.figure(figsize=(W * ma.MM, H * ma.MM), facecolor=ma.SURFACE)
    ax = fig.add_axes([left / W, leg_h / H, grid_w / W, grid_h / H])
    ax.set_facecolor(ma.SURFACE)
    y = {t: i for i, t in enumerate(rows)}
    for t in rows:
        ax.axhline(y[t], color=ma.GRID, linewidth=0.35, zorder=0)
    xs, ys, ss, cs, gx, gy, gs = [], [], [], [], [], [], []
    for j, col in enumerate(prev.columns):
        for t in rows:
            p = prev.at[t, col]
            if not p > 0:
                continue
            if col in grey_cols:
                gx.append(j); gy.append(y[t]); gs.append(p * mb.D_MAX ** 2)
            else:
                xs.append(j); ys.append(y[t]); ss.append(p * mb.D_MAX ** 2); cs.append(ra.at[t, col] * 100)
    sc = ax.scatter(xs, ys, s=ss, c=cs, cmap=mb.CMAP, norm=mb.NORM, edgecolors=ma.SURFACE, linewidths=0.3, zorder=3)
    if gx:
        ax.scatter(gx, gy, s=gs, color=mb.NO_ABUNDANCE, edgecolors=ma.SURFACE, linewidths=0.3, zorder=3)
    ax.set_xlim(-0.6, ncol - 0.4)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xticks(range(ncol), col_labels)
    ax.xaxis.tick_top()
    shown = [NAMES.get(names[t], names[t]) for t in rows]
    ax.set_yticks(range(len(rows)), [MIXED.get(x, x) for x in shown], fontstyle="italic")
    for tl, x in zip(ax.get_yticklabels(), shown):
        if x in MIXED:
            tl.set_fontstyle("normal")   # the $\it{}$ parts carry the italics
    ax.tick_params(which="both", length=0, colors=ma.INK2)
    if ncol > 5:
        plt.setp(ax.get_xticklabels(), rotation=50, ha="left", rotation_mode="anchor")
    for s in ax.spines.values():
        s.set_visible(False)
    to_x = 1 / col_mm
    x_st = ncol - 0.4 + 2 * to_x
    for t in rows:
        st = status(t)
        ax.text(x_st, y[t], st, va="center", ha="left", fontsize=5.6, clip_on=False, color=ma.MUTED if st == "no contamination flag" else ma.INK)
    xb = ncol - 0.4 + (st_w + 1) * to_x
    start = 0
    for cls, m in groups:
        end = start + len(m) - 1
        ax.plot([xb, xb], [start - 0.35, end + 0.35], color=ma.AXIS, linewidth=0.8, clip_on=False, solid_capstyle="butt")
        ax.text(xb + 0.15, (start + end) / 2, cls, va="center", ha="left", fontsize=5.6, color=ma.INK2, clip_on=False)
        if start:
            ax.axhline(start - 0.5, color=ma.AXIS, linewidth=0.5, zorder=1)
        start = end + 1
    hs = [matplotlib.lines.Line2D([], [], linestyle="none", marker="o", markersize=np.sqrt(v / 100) * mb.D_MAX, markerfacecolor=ma.MUTED,
                                  markeredgecolor="none", label=f"{v}%") for v in (10, 25, 50, 100)]
    leg = fig.legend(handles=hs, title="Prevalence", ncol=4, loc="upper left", bbox_to_anchor=(left / W, (leg_h - 3) / H), frameon=False,
                     labelcolor=ma.INK2, handletextpad=0.3, columnspacing=1.0, borderpad=0, alignment="left")
    leg.get_title().set_color(ma.INK)
    cax = fig.add_axes([left / W, 8 / H, 50 / W, 2.6 / H])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal", extend="both", extendfrac=0.05)
    cb.set_ticks([0.1, 0.3, 1, 3, 10, 30], labels=["0.1", "0.3", "1", "3", "10", "30"])
    cb.minorticks_off()
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=ma.INK2, length=0, labelsize=6)
    fig.text(left / W, 12 / H, "Median relative abundance where detected (%)", ha="left", va="bottom", color=ma.INK, fontsize=6.5)
    fig.text((left + 68) / W, (leg_h - 3) / H, "\n".join(notes), va="top", ha="left", fontsize=5.8, color=ma.INK2, linespacing=1.35)
    ma.save(fig, out)


def long_table(k, n, rel, out):
    t = pd.DataFrame({"k": k.stack(), "n": n.stack(), "median_rel": rel.stack()}).reset_index()
    t.columns = ["taxon_id", "column", "k", "n", "median_rel"]
    t["taxon_name"] = t.taxon_id.map(names)
    t.to_csv(out, sep="\t", index=False)


# country map, as atlas foot_figure
d = pd.read_csv(mb.TABLES / "detections_genus_long.tsv", sep="\t")
foot = md[(md.tissue == "foot") & ~md.flowcell.isin(ma.BATCH_FLOWCELLS)]
n_batch = int(((md.tissue == "foot") & md.flowcell.isin(ma.BATCH_FLOWCELLS)).sum())
cols = [c for c in mb.NORTH_TO_SOUTH if c in set(foot.country_name)]
n = foot.groupby("country_name").size()
det = d[d.detected & d.sample_code.isin(foot.sample_code)].merge(foot[["sample_code", "country_name"]], on="sample_code")
g = det.groupby(["taxon_id", "country_name"]).agg(k=("sample_code", "size"), med=("merged_rel_abundance", "median")).reset_index()
g["prev"] = g.k / g.country_name.map(n)
prev = g.pivot(index="taxon_id", columns="country_name", values="prev").reindex(columns=cols).fillna(0)
ra = g.pivot(index="taxon_id", columns="country_name", values="med").reindex(columns=cols)
ks = g.pivot(index="taxon_id", columns="country_name", values="k").reindex(columns=cols).fillna(0)
overall = det.groupby("taxon_id").size().sort_values(ascending=False)
pick = overall[overall >= 5].head(30).index
groups = mb.order_rows(list(pick), prev.loc[pick])
notes = [f"Healthy foot, {len(foot)} samples; n in brackets; countries north to south. {n_batch} samples from the three batch",
         "flowcells are left out. Describes where genera were detected; it does not test country differences: Russia and most of",
         "Ireland come from single flowcells. Status and reasons for each genus: contamination_categories.tsv."]
draw(prev, ra, [f"{c} ({n[c]})" for c in cols], groups, set(), notes, HERE / "figures/bubble_country_status", mb.COL_MM)
ni = pd.DataFrame({c: n[c] for c in cols}, index=list(pick))
long_table(ks.loc[pick], ni, ra.loc[pick], HERE / "figures/bubble_country_status.tsv")
print("country map", len(pick), "genera,", len(foot), "samples, left out", n_batch)
# tissue map, as atlas tissue_figure
sel = set()
MIN_DET = {"foot": 2, "mantle": 2, "haemolymph": 3}   # hemolymph: 16 genera tie at 2 of 6
for t in TISSUES:
    sel.update(a[(a.tissue == t) & (a.n_detected >= MIN_DET[t])].head(12).taxon_id)
sel = sorted(sel)
prev = a.pivot_table(index="taxon_id", columns="tissue", values="prevalence").reindex(columns=TISSUES).fillna(0)
ra = a.pivot_table(index="taxon_id", columns="tissue", values="median_rel_abundance_when_detected").reindex(columns=TISSUES)
ks = a.pivot_table(index="taxon_id", columns="tissue", values="n_detected").reindex(columns=TISSUES).fillna(0)
ns = a.groupby("tissue").n_samples.first().reindex(TISSUES)
groups = mb.order_rows(sel, prev.loc[sel])
labels = {k: v.replace("Haemolymph", "Hemolymph").replace("from\ncontaminated\nruns", "on batch\nflowcells")
          for k, v in ma.tissue_labels(md).items()}  # US spelling; "batch", since there are no blanks
# fix 4: run rule on foot (non-circular for genera other than Brevundimonas/Agrobacterium, which define the batch set)
foot_all = md[md.tissue == "foot"]
on_batch = foot_all.flowcell.isin(ma.BATCH_FLOWCELLS)
fb, fo = set(foot_all[on_batch].sample_code), set(foot_all[~on_batch].sample_code)
dd = d[d.detected]
def tissue_status(t):
    st = label(t)
    s = set(dd[dd.taxon_id == t].sample_code)
    if st != "looks like contamination" and len(s & fb) / len(fb) >= 0.5 and len(s & fo) / len(fo) < 0.1:
        return "follows batch flowcells"
    return st
n_mb = int((md.tissue == "mantle").sum()), int(((md.tissue == "mantle") & md.flowcell.isin(ma.BATCH_FLOWCELLS)).sum())
hits = [t for t in sel if tissue_status(t) == "follows batch flowcells"]
def fr(t, pool):
    return f"{len(set(dd[dd.taxon_id == t].sample_code) & pool)}/{len(pool)}"
hit_txt = ", ".join(f"$\\it{{{names[t].split()[0]}}}$ {fr(t, fb)} vs {fr(t, fo)}" for t in sorted(hits, key=lambda t: names[t]))
n_hem = int(((a.tissue == "haemolymph") & (a.n_detected >= MIN_DET["haemolymph"])).sum())
notes = ["Healthy samples only; tumors are not on this map. Gray bubbles: hemolymph is whole-genome amplified, so prevalence only.",
         f"Rows: the 12 most prevalent genera in foot and in mantle, and the {n_hem} detected in at least 3 of 6 hemolymph samples.",
         f"{n_mb[1]} of {n_mb[0]} mantle and {n_batch} of {int((md.tissue == 'foot').sum())} foot samples are on three batch flowcells that carry "
         r"one $\it{Brevundimonas}$ and one $\it{Agrobacterium}$ strain,",
         "so mantle is not comparable with foot. Status comes from foot samples. Follows batch flowcells: in at least 50% of foot samples",
         f"on those flowcells and under 10% elsewhere ({hit_txt}),",
         "unless already \u201clooks like contamination\u201d.",
         "Favored by WGA (not from foot): a circular ssDNA virus that amplification copies preferentially."]
draw(prev, ra, [labels[t] for t in TISSUES], groups, set(ma.ABUNDANCE_NOT_SHOWN), notes, HERE / "figures/bubble_tissue_status", 19,
     status=tissue_status)
ni = pd.DataFrame({t: ns[t] for t in TISSUES}, index=sel)
long_table(ks.loc[sel], ni, ra.loc[sel], HERE / "figures/bubble_tissue_status.tsv")
print("tissue map", len(sel), "genera, columns", TISSUES, ns.to_dict())
