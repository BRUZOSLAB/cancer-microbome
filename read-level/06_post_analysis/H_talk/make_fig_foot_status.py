#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_foot_status.py
# Purpose: healthy-foot prevalence with the specific problem behind each genus
#          (slide R3).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_foot_status.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_foot_status.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_foot_status.py - healthy-foot prevalence with the specific problem behind each genus (slide R3).

Bar = samples with the genus detected; dark part = detections BLAST confirmed. The matrix gives the evidence,
so a caution from a published list is not read as a contamination verdict. contamination_categories.tsv
holds the same columns, with the numbers behind them, for every foot genus.

Possible contamination
  kit_list        on a published reagent-contaminant list (atlas flag reagent_list); says nothing about our data
  varies_by_run   detection depends on the sequencing run (atlas flag flowcell_batch)
  dilutes         share falls as microbial reads rise: foot samples with >= 5 reads, at least 10 such samples,
                  rho <= -0.40 (the battery's rule) and below the 2.5% quantile of the low-count null. For mostly
                  Kaiju genera this can be classifier noise, because noise scales with non-host reads
  decontam_call   decontam frequency test on healthy foot with true load, p < 0.1 (low power here without blanks; a call
                  counts, no call does not). Not the pooled test in the atlas: its load is inflated for BAM libraries
  human_strain    reads >= 99% identical to a human-associated species, genome-wide (t4_verdicts tag R)
  collection_batch  co-occurs with Acinetobacter, Pseudomonas, Stenotrophomonas and Psychrobacter inside a site-year (q < 0.05)
                  and drops in 2019-20 collections on the flowcells that carry both periods (q < 0.05). origin_membership.tsv
  lab_like        dilutes, follows the run at least as much as the place, run q < 0.05 (detection or log share). origin_tests.tsv
Origin
  origin_unknown  genuine DNA of unknown source (atlas flag verify_origin)
Weak identification
  no_blast        BLAST confirmed fewer than a quarter of the detections
  mostly_kaiju    at least half of the reads come from Kaiju, which is far noisier than Kraken 2 on cockle DNA
  animal_reads    most BLAST hits are animal (atlas flag animal_dna)
Status, first match wins: looks like contamination = contamination verdict high, or Brevundimonas and Agrobacterium, which
are tied to four sequencing runs within the same site and year (26/26 vs 23/144 and 25/26 vs 0/144, atlas/README.md);
unconfirmed = no_blast; looks like contamination = lab_like; follows collection batch = collection_batch; origin open = any
other mark under possible contamination or origin; otherwise no contamination flag. Inputs: C_contam_misassign/atlas_genus_flagged.tsv,
tables/genus_counts_long.tsv, samples_all.tsv, t4_verdicts.tsv, library_totals.tsv, origin_tests.tsv, origin_membership.tsv.
"""
import multiprocessing as mp
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
C = HERE.parent / "C_contam_misassign"
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.path.insert(0, str(C / "scripts"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette, rcParams, wilson, save)
import stats_np as S  # noqa: E402

TOP, B, MIN_READS, MIN_N = 25, 2000, 5, 10
RUN_CONTAMINANTS = {"Brevundimonas", "Agrobacterium"}
REASONS = {"reagent_list": "kit list", "flowcell_batch": "run", "human_skin": "human skin genus", "human_gut": "human gut genus",
           "human_other": "human genus", "host_noise": "host noise", "animal_dna": "animal reads", "wga_ssdna_virus": "WGA virus",
           "verify_origin": "real DNA, source unknown", "verify_name": "name unverified", "verify_pathogen_name": "name unverified",
           "run1_artefact": "run artifact"}
NAMES = {"Renibacterium-related (not R. salmoninarum)": "Renibacterium sp."}
COLS = [("kit_list", "Kit list"), ("varies_by_run", "Varies by run"), ("dilutes", "Dilutes"), ("decontam_call", "decontam call"),
        ("human_strain", "Human strain"), ("collection_batch", "Collection batch"), ("origin_unknown", "Origin unknown"), ("no_blast", "No BLAST support"),
        ("mostly_kaiju", "Mostly Kaiju"), ("animal_reads", "Animal reads")]
d = pd.read_csv(C / "atlas_genus_flagged.tsv", sep="\t", keep_default_na=False)
d = d[d.tissue == "foot"].copy()
for c in ("n_detected", "n_samples", "n_blast_approved"):
    d[c] = pd.to_numeric(d[c]).astype(int)
d["share_kaiju"] = pd.to_numeric(d.share_reads_kaiju, errors="coerce").fillna(0)
v = pd.read_csv(C / "tables/t4_verdicts.tsv", sep="\t", keep_default_na=False).set_index("taxon_id").evidence_tags
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
s = s[(s.tissue == "healthy_foot") & (s.N_merged > 0)]
N = s.N_merged.to_numpy(int)
load = pd.read_csv(HERE / "library_totals.tsv", sep="\t").set_index("sample_code").load_true.reindex(s.index).to_numpy(float)
g = g[g.sample_code.isin(s.index)]
by = {k: x.set_index("sample_code").merged_reads for k, x in g.groupby("taxon_id")}


def rho(r):
    k = r >= MIN_READS
    if k.sum() < MIN_N:
        return np.nan, int(k.sum())
    return S.spearman(np.log(r[k] / N[k]), np.log(load[k]))[0], int(k.sum())


def one(tid):
    rng = np.random.default_rng(20261031 + int(tid))
    r = by[int(tid)].reindex(s.index).fillna(0).to_numpy(int) if int(tid) in by else np.zeros(len(s), int)
    obs, n5 = rho(r)
    dp = S.decontam_frequency(r / N, load)[0] if (r > 0).sum() >= 10 else np.nan
    lo = np.nan
    if np.isfinite(obs):
        share = np.clip(r / N, 0, 1)
        nl = np.array([rho(rng.binomial(N, rng.permutation(share)))[0] for _ in range(B)])
        lo = np.nanquantile(nl, .025)
    return obs, n5, lo, dp


with mp.Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 1))) as pool:
    d[["rho_ge5", "n_ge5", "null_lo", "decontam_p"]] = pool.map(one, d.taxon_id.tolist())
fl = d["flags"]
d["kit_list"] = fl.str.contains("reagent_list")
d["varies_by_run"] = fl.str.contains("flowcell_batch")
d["dilutes"] = (d.rho_ge5 < d.null_lo) & (d.rho_ge5 <= -0.40)
d["decontam_call"] = d.decontam_p < 0.1
d["human_strain"] = d.taxon_id.astype(int).map(v).fillna("").str.contains("R")
d["origin_unknown"] = fl.str.contains("verify_origin")
d["no_blast"] = d.n_blast_approved / d.n_detected.clip(lower=1) < 0.25
d["mostly_kaiju"] = d.share_kaiju >= 0.5
d["animal_reads"] = fl.str.contains("animal_dna")
o = pd.read_csv(HERE / "origin_tests.tsv", sep="\t").set_index("taxon_id").reindex(d.taxon_id.astype(int))
m = pd.read_csv(HERE / "origin_membership.tsv", sep="\t").set_index("genus").reindex(d.taxon_name.str[:28])
d["lab_like"] = (d.dilutes.to_numpy() & (o.eta_run_det >= o.eta_place_det).to_numpy() & ((o.q_run_det < .05) | (o.q_run_log < .05)).to_numpy())
d["collection_batch"] = ((m.q < .05) & (m.q_era < .05) & (m["same_fc_early_%"] > m["same_fc_late_%"])).to_numpy()
d["eta_run"], d["eta_place"], d["early_pct"], d["late_pct"] = o.eta_run_det.to_numpy(), o.eta_place_det.to_numpy(), m["same_fc_early_%"].to_numpy(), m["same_fc_late_%"].to_numpy()


def reasons(r):
    out = [REASONS[f] for f in r["flags"].split(";") if f in REASONS]
    out += [t for c, t in (("dilutes", "dilutes"), ("decontam_call", "decontam"), ("human_strain", "human strain"), ("collection_batch", "collection batch"), ("lab_like", "follows run"), ("no_blast", "no BLAST"), ("mostly_kaiju", "Kaiju")) if r[c]]
    return ", ".join(dict.fromkeys(out))


def status(r):
    if r.contamination_risk == "high" or r.taxon_name in RUN_CONTAMINANTS:
        return "looks like contamination"
    if r.no_blast:
        return "unconfirmed"
    if r.lab_like:
        return "looks like contamination"
    if r.collection_batch:
        return "follows collection batch"
    if r.kit_list or r.varies_by_run or r.origin_unknown or r.dilutes or r.decontam_call:
        return "origin open"
    return "no contamination flag"


d["status"] = d.apply(status, axis=1)
d["reasons"] = d.apply(reasons, axis=1)
d = d.sort_values(["n_detected", "taxon_name"], ascending=[False, True]).reset_index(drop=True)
keep = ["taxon_id", "taxon_name", "n_detected", "n_samples", "n_blast_approved", "share_kaiju", "rho_ge5", "n_ge5", "null_lo", "decontam_p",
        "eta_run", "eta_place", "early_pct", "late_pct", "flags", "contamination_risk", "status", "reasons", "lab_like"] + [c for c, _ in COLS]
d[keep].round(4).to_csv(HERE / "contamination_categories.tsv", sep="\t", index=False)
print("rows", len(d), d.status.value_counts().to_dict())
print(d[[c for c, _ in COLS]].sum().to_dict())
t = d.head(TOP).reset_index(drop=True)
n = t.n_samples.to_numpy(float)
k = t.n_detected.to_numpy(float)
lo, hi = ma.wilson(k, n)
y = np.arange(len(t))[::-1]
fig, (ax, mx) = plt.subplots(1, 2, sharey=True, figsize=(183 * ma.MM, 128 * ma.MM), facecolor=ma.SURFACE,
                             gridspec_kw={"width_ratios": [3, 3.3], "wspace": 0.03})
ma.style_axes(ax)
ax.xaxis.grid(True, color=ma.GRID, linewidth=0.4)
ax.set_axisbelow(True)
conf = t.n_blast_approved.to_numpy(float) / n * 100
all_ = k / n * 100
ax.barh(y, conf, height=0.72, color=ma.SERIES[0], linewidth=0, zorder=2)
ax.barh(y, all_ - conf, left=conf, height=0.72, color=ma.SERIES[0], alpha=0.28, linewidth=0, zorder=2)
ax.hlines(y, lo * 100, hi * 100, color=ma.INK, lw=0.6, zorder=3)
ax.set_yticks(y, [NAMES.get(a, a) for a in t.taxon_name], fontstyle="italic")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 80)
ax.set_ylim(-0.7, len(t) - 0.3)
ax.set_xlabel(f"Healthy foot samples with the genus detected (%, n = {int(n[0])})")
ax.legend(handles=[Patch(color=ma.SERIES[0], label="confirmed by BLAST"), Patch(color=ma.SERIES[0], alpha=0.28, label="not confirmed by BLAST")],
          frameon=False, loc="lower right", labelcolor=ma.INK2)
mx.set_axis_off()
mx.set_xlim(-0.6, len(COLS) + 3.4)
for i, (c, lab) in enumerate(COLS):
    mx.text(i, len(t) - 0.2, lab, rotation=55, ha="left", va="bottom", fontsize=6, color=ma.INK2, clip_on=False)
    hit = t[c].to_numpy(bool)
    mx.scatter(np.full(hit.sum(), i), y[hit], s=11, color=ma.INK, linewidths=0, zorder=3)
for yi in y:
    mx.plot([-0.5, len(COLS) - 0.5], [yi, yi], color=ma.GRID, lw=0.4, zorder=1)
for xs in (5.5, 6.5):
    mx.plot([xs, xs], [-0.5, len(t) - 0.5], color=ma.AXIS, lw=0.5, zorder=1)
for yi, a in zip(y, t.status):
    mx.text(len(COLS) - 0.3, yi, a, va="center", ha="left", fontsize=6, color=ma.MUTED if a == "no contamination flag" else ma.INK)
ma.save(fig, HERE / "figures/foot_status_slide")
print(t[["taxon_name", "n_detected", "status"] + [c for c, _ in COLS]].replace({True: "x", False: "."}).to_string(index=False))
print(t[["taxon_name", "rho_ge5", "n_ge5", "null_lo", "decontam_p", "share_kaiju"]].round(3).to_string(index=False))
