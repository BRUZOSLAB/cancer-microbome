#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_figures.py
# Purpose: Three figures of the paired tumor vs host test at species level
#          (Kaiju, 17 pairs, tiers 1-2), after reproducing the published
#          q-values.
# Inputs:  results/11_paired_test/paired_results_kaiju_species.tsv and the
#          Kaiju tables (CaMi run 1); CaMi bin/_stats_common.py.
# Outputs: figA_result_overview, figB_example_species, figC_how_solid (.png,
#          .svg); data_*.csv; results_summary.json (next to the script).
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/02_group_update_2026-09-14/make_figures.py
# ------------------------------------------------------------------------------
"""
Three compact figures for the 2026-09-14 group update: the paired tumour vs
healthy-tissue test at SPECIES level (Kaiju), 17 pairs (tiers 1-2).

Re-uses the pipeline's own tested sign-flip test from cockle-microbiome/bin,
and first re-computes the published result to prove the figures show the same
numbers as results/11_paired_test/paired_results_kaiju_species.tsv.

RUN   python make_figures.py   (after sourcing config/paths.env)
"""

from __future__ import annotations

import os
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

ROOT = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
RES = ROOT / "results"
sys.path.insert(0, os.path.join(os.environ.get("CAMI_DIR", str(ROOT / "cockle-microbiome")), "bin"))
from _stats_common import clr, exact_sign_flip_p  # noqa: E402

OUT = Path(__file__).resolve().parent
METHOD, RANK = "kaiju", "species"
PSEUDO, MIN_PREV = 0.5, 0.5

# --- look (reference palette, light mode) -------------------------------------
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, NEUTRAL, SURFACE = "#e1e0d9", "#c3c2b7", "#c3c2b7", "#ffffff"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "legend.frameon": False,
})

GROUPS = [  # label, colour, rule
    ("Spirochetes (lower in tumour)", BLUE),
    ("Endozoicomonas (lower in tumour)", AQUA),
    ("Other species, lower in tumour", INK2),
    ("Marine species, higher in tumour", ORANGE),
]


def group_of(name: str, change: float) -> str:
    if change > 0:
        return GROUPS[3][0]
    if re.search(r"(?i)spiroch|breznakiella", name):
        return GROUPS[0][0]
    if name.startswith("Endozoicomonas"):
        return GROUPS[1][0]
    return GROUPS[2][0]


def fmt(nm: str) -> str:
    """Italicise the Latin part of a species name; 'Candidatus' becomes a plain 'Ca.'."""
    w = nm.split(" ")
    pre = ""
    if w[0] == "Candidatus":
        pre, w = "Ca. ", w[1:]
    if len(w) >= 2 and w[1].islower() and w[1] not in ("sp.", "bacterium"):
        latin, rest = " ".join(w[:2]), " ".join(w[2:])
    else:
        latin, rest = w[0], " ".join(w[1:])
    return pre + "$\\it{" + latin.replace(" ", "\\ ") + "}$" + (" " + rest if rest else "")


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    o = np.argsort(p)
    r = p[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(n)
    q[o] = np.minimum(r, 1.0)
    return q


# --- data ---------------------------------------------------------------------
counts = pl.read_parquet(RES / "09_tables/counts_long.parquet").filter(
    (pl.col("method") == METHOD) & (pl.col("rank") == RANK) & ~pl.col("is_host_artifact"))
meta = pl.read_csv(RES / "09_tables/sample_metadata.tsv", separator="\t",
                   infer_schema_length=10000)
pairs = pl.read_csv(RES / "10_pairs/pairs.tsv", separator="\t").filter(pl.col("tier") <= 2)
names = dict(counts.select("taxon_id", "taxon_name").unique("taxon_id").iter_rows())


def wide_for(codes):
    w = (counts.filter(pl.col("sample_code").is_in(codes))
         .group_by("sample_code", "taxon_id").agg(pl.col("reads").sum())
         .pivot(on="taxon_id", index="sample_code", values="reads").fill_null(0))
    w = pl.DataFrame({"sample_code": codes}).join(w, on="sample_code", how="left").fill_null(0)
    cols = [c for c in w.columns if c != "sample_code"]
    return w.select(cols).to_numpy().astype(float), [int(c) for c in cols]


def paired_test(pr):
    """Same steps as bin/paired_test.py: prevalence filter, +0.5, CLR, exact sign flip, BH."""
    t, h = pr["tumour_code"].to_list(), pr["host_code"].to_list()
    mat, ids = wide_for(t + h)
    keep = (mat > 0).mean(axis=0) >= MIN_PREV
    mat, ids = mat[:, keep], [i for i, k in zip(ids, keep) if k]
    c = clr(mat + PSEUDO)
    n = len(t)
    d = c[:n] - c[n:]
    p = np.array([exact_sign_flip_p(d[:, j])[0] for j in range(d.shape[1])])
    return dict(ids=ids, clr=c, diffs=d, p=p, q=bh(p), n=n)


# --- 0. reproduce the published result ----------------------------------------
main = paired_test(pairs)
n = main["n"]
pub = pl.read_csv(RES / f"11_paired_test/paired_results_{METHOD}_{RANK}.tsv", separator="\t")
pub_q = dict(zip(pub["taxon_id"], pub["q_bh"]))
max_dev = max(abs(pub_q[i] - q) for i, q in zip(main["ids"], main["q"]))
assert max_dev < 1e-9, f"re-computed q differs from published by {max_dev}"

d_mean = main["diffs"].mean(axis=0)
sig_idx = [j for j in np.argsort(main["q"]) if main["q"][j] < 0.05]
sig_ids = [main["ids"][j] for j in sig_idx]
grp = {main["ids"][j]: group_of(names[main["ids"][j]], d_mean[j]) for j in sig_idx}
group_counts = {g: sum(v == g for v in grp.values()) for g, _ in GROUPS}

# --- checks -------------------------------------------------------------------
t1 = paired_test(pairs.filter(pl.col("tier") == 1))
t2 = paired_test(pairs.filter(pl.col("tier") == 2))


def diff_for(res, tid):
    return float(res["diffs"][:, res["ids"].index(tid)].mean()) if tid in res["ids"] else np.nan


testable = [i for i in sig_ids if not np.isnan(diff_for(t1, i)) and not np.isnan(diff_for(t2, i))]
agree = sum(np.sign(diff_for(t1, i)) == np.sign(diff_for(t2, i)) for i in testable)

held = {i: 0 for i in sig_ids}
for r in range(pairs.height):
    res = paired_test(pairs.with_row_index("r").filter(pl.col("r") != r).drop("r"))
    s = {res["ids"][j] for j in np.flatnonzero(res["q"] < 0.05)}
    for i in sig_ids:
        held[i] += int(i in s)
held_v = np.array(list(held.values()))
buckets = [("All 17 re-runs", int((held_v == 17).sum())),
           ("13–16", int(((held_v >= 13) & (held_v < 17)).sum())),
           ("9–12", int(((held_v >= 9) & (held_v < 13)).sum())),
           ("Fewer than 9", int((held_v < 9).sum()))]

# --- FIGURE A: the result at a glance -----------------------------------------
y = -np.log10(main["p"])
sig = main["q"] < 0.05
fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw={"width_ratios": [1.6, 1]})
ax.scatter(d_mean[~sig], y[~sig], s=10, color=NEUTRAL, lw=0, alpha=0.6,
           label=f"No clear difference ({int((~sig).sum()):,})")
for g, col in GROUPS:
    js = [j for j in sig_idx if grp[main["ids"][j]] == g]
    ax.scatter(d_mean[js], y[js], s=48, color=col, edgecolor=SURFACE, lw=1.2, zorder=3,
               label=f"{g} ({len(js)})")
cut = y[sig].min()
ax.axhline(cut, color=MUTED, lw=1, ls="--")
ax.text(d_mean.min(), cut + 0.06, "clear difference above this line", color=INK2,
        fontsize=10, va="bottom")
ax.axvline(0, color=AXIS, lw=1)
ax.set_xlabel("← lower in tumour        average change (log scale)        higher in tumour →")
ax.set_ylabel("Strength of evidence (higher = stronger)")
ax.set_title(f"{len(main['ids']):,} bacterial species tested in {n} cockles", loc="left")
ax.legend(loc="upper left", bbox_to_anchor=(0, -0.14), ncol=2, fontsize=10.5)

labels = [g for g, _ in GROUPS]
cols = [c for _, c in GROUPS]
vals = [group_counts[g] for g in labels]
yy = np.arange(len(labels))[::-1]
bx.barh(yy, vals, color=cols, height=0.6)
for k, v in enumerate(vals):
    bx.text(v + 0.4, yy[k], str(v), va="center", fontsize=13, color=INK)
bx.set_yticks(yy, [l.replace(" (", "\n(").replace(", ", ",\n") for l in labels], fontsize=11)
bx.set_xlim(0, max(vals) + 4)
bx.grid(axis="y", visible=False)
bx.set_xlabel("Number of species with a clear difference")
bx.set_title(f"{len(sig_idx)} species clearly differ", loc="left")
fig.suptitle("Tumour vs the same cockle's healthy tissue: resident bacteria go down, "
             "marine bacteria go up", x=0.01, ha="left", fontsize=15, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.94))
save(fig, "figA_result_overview")

# --- FIGURE B: six examples, one line per cockle ------------------------------
examples = ["Endozoicomonas sp. 4G", "Spirochaeta sp. LUC14_002_19_P3", "Acinetobacter junii",
            "Candidatus Colwellia aromaticivorans", "Planctomycetes bacterium Pla163",
            "Colwellia polaris"]
by_name = {names[i]: i for i in main["ids"]}
fig, axes = plt.subplots(2, 3, figsize=(13, 8.5))
per_cockle = []
for ax, nm in zip(axes.flat, examples):
    j = main["ids"].index(by_name[nm])
    c = main["clr"][:, j]
    t, h = c[:n], c[n:]
    for a, b in zip(h, t):
        ax.plot([0, 1], [a, b], color=NEUTRAL, lw=1.2, zorder=1)
    ax.scatter(np.zeros(n), h, s=36, color=BLUE, edgecolor=SURFACE, lw=1.5, zorder=3)
    ax.scatter(np.ones(n), t, s=36, color=ORANGE, edgecolor=SURFACE, lw=1.5, zorder=3)
    ax.plot([0, 1], [np.median(h), np.median(t)], color=INK, lw=2.5, zorder=4)
    up = int((t > h).sum())
    word, k = ("higher", up) if up > n / 2 else ("lower", n - up)
    ax.set_title(f"{fmt(nm)}\n{k} of {n} cockles {word} in tumour", fontsize=12)
    ax.set_xticks([0, 1], ["Healthy\ntissue", "Tumour"])
    ax.set_xlim(-0.3, 1.3)
    ax.grid(axis="x", visible=False)
    for kk, r in enumerate(pairs.iter_rows(named=True)):
        per_cockle.append({"species": nm, "cockle": r["individual"],
                           "healthy_tissue_value": float(h[kk]), "tumour_value": float(t[kk])})
for ax in axes[:, 0]:
    ax.set_ylabel("Relative amount\n(log scale, 0 = average species)")
fig.suptitle("Six examples. Each grey line is one cockle; black = middle value.\n"
             "Top row: resident bacteria (lower in tumour). Bottom row: marine bacteria (higher in tumour).",
             x=0.01, ha="left", fontsize=13, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.92))
save(fig, "figB_example_species")

# --- FIGURE C: how solid is it, and why 17 pairs ------------------------------
fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 5.8))
yb = np.arange(len(buckets))[::-1]
ax.barh(yb, [b[1] for b in buckets], color=BLUE, height=0.6)
for k, (_, v) in enumerate(buckets):
    ax.text(v + 0.5, yb[k], str(v), va="center", fontsize=13, color=INK)
ax.set_yticks(yb, [b[0] for b in buckets])
ax.set_xlim(0, max(b[1] for b in buckets) + 6)
ax.grid(axis="y", visible=False)
ax.set_xlabel(f"Number of the {len(sig_idx)} species")
ax.set_ylabel("Times the species stayed clear")
ax.set_title("Leave each cockle out in turn and re-test (17 re-runs)", loc="left")

ns = np.arange(5, 21)
bar = 0.05 / len(main["ids"])
bx.plot(ns, 2.0 / 2.0 ** ns, color=BLUE, lw=2, marker="o", ms=5,
        label="Best possible p (every cockle agrees)")
bx.axhline(bar, color=ORANGE, lw=1.8, ls="--",
           label=f"Bar the strongest species must pass ({len(main['ids']):,} tested)")
for nn, lab in ((9, "9 foot pairs only:\ncan never pass"), (17, "17 pairs (used):\njust passes")):
    v = 2.0 / 2.0 ** nn
    bx.scatter([nn], [v], s=120, color=INK, edgecolor=SURFACE, lw=2, zorder=5)
    bx.annotate(lab, (nn, v), xytext=(10, 12), textcoords="offset points", fontsize=11, color=INK)
bx.set_yscale("log")
bx.set_xlabel("Number of tumour / healthy-tissue pairs")
bx.set_ylabel("p-value (log scale)")
bx.set_title("Why we need all 17 pairs", loc="left")
bx.legend(loc="lower left", fontsize=10.5)
fig.suptitle("How solid is the result?", x=0.01, ha="left", fontsize=15, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.93))
save(fig, "figC_how_solid")

# --- cohort context (numbers only, no test) -----------------------------------
a = meta.filter(pl.col("analysed"))
ctx_groups = [("healthy_cockle_foot", "healthy", "native", "foot"),
              ("sick_cockle_foot", "matched host", "native", "foot"),
              ("sick_cockle_tumour", "tumor", "native", "haemolymph")]
codes, gl = [], []
for lab, st, prep, tis in ctx_groups:
    cs = a.filter((pl.col("disease_status") == st) & (pl.col("dna_prep") == prep)
                  & (pl.col("tissue_name") == tis))["sample_code"].to_list()
    codes += cs
    gl += [lab] * len(cs)
gl = np.array(gl)
mat_all, ids_all = wide_for(codes)
pos = {t: k for k, t in enumerate(ids_all)}
m = np.column_stack([mat_all[:, pos[i]] if i in pos else np.zeros(len(codes)) for i in main["ids"]])
c_all = clr(m + PSEUDO)
med = {g: np.median(c_all[gl == g], axis=0) for g, *_ in ctx_groups}
lower_js = [j for j in sig_idx if d_mean[j] < 0]
higher_js = [j for j in sig_idx if d_mean[j] > 0]
context = {
    "group_sizes": {g: int((gl == g).sum()) for g, *_ in ctx_groups},
    "lower_in_tumour_species": len(lower_js),
    "lower_species_sick_foot_above_healthy_foot": int(sum(med["sick_cockle_foot"][j] > med["healthy_cockle_foot"][j] for j in lower_js)),
    "lower_species_tumour_below_healthy_foot": int(sum(med["sick_cockle_tumour"][j] < med["healthy_cockle_foot"][j] for j in lower_js)),
    "higher_in_tumour_species": len(higher_js),
    "higher_species_tumour_above_healthy_foot": int(sum(med["sick_cockle_tumour"][j] > med["healthy_cockle_foot"][j] for j in higher_js)),
    "higher_species_sick_foot_above_healthy_foot": int(sum(med["sick_cockle_foot"][j] > med["healthy_cockle_foot"][j] for j in higher_js)),
    "examples": {nm: {g: round(float(med[g][main["ids"].index(by_name[nm])]), 2) for g, *_ in ctx_groups}
                 for nm in examples},
}

# --- data files + summary -----------------------------------------------------
pl.DataFrame({
    "species": [names[i] for i in main["ids"]],
    "average_change_log": d_mean,
    "cockles_higher_in_tumour": (main["diffs"] > 0).sum(axis=0),
    "cockles_total": np.full(len(main["ids"]), n),
    "p": main["p"], "q": main["q"],
    "clear_difference": main["q"] < 0.05,
    "group": [grp.get(i, "") for i in main["ids"]],
    "times_stayed_clear_leave_one_out": [held.get(i, None) for i in main["ids"]],
}).sort("q").write_csv(OUT / "data_all_species.csv")
pl.DataFrame(per_cockle).write_csv(OUT / "data_six_examples_per_cockle.csv")

summary = {
    "level": f"{METHOD} / {RANK}",
    "reproduced_published_q_max_difference": max_dev,
    "pairs": n, "species_tested": len(main["ids"]), "clear_differences": len(sig_idx),
    "lower_in_tumour": len(lower_js), "higher_in_tumour": len(higher_js),
    "groups": group_counts,
    "leave_one_out_buckets": dict(buckets),
    "split_halves": {"testable_in_both": len(testable), "same_direction": int(agree),
                     "foot_pairs_alone_clear": int((t1["q"] < 0.05).sum()),
                     "other_tissue_pairs_alone_clear": int((t2["q"] < 0.05).sum())},
    "best_possible_p": {"17_pairs": 2 / 2 ** 17, "9_pairs": 2 / 2 ** 9},
    "bar_for_strongest_species": bar,
    "cohort_context": context,
}
(OUT / "results_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
