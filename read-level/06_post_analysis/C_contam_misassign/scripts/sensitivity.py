# ------------------------------------------------------------------------------
# sensitivity.py
# Purpose: recompute the healthy-tissue genus atlas with a set of taxa removed.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/sensitivity.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/sensitivity.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""sensitivity.py - recompute the healthy-tissue genus atlas with a set of taxa removed.

Removing taxa shrinks each sample's denominator, so the 1% clause shifts for every other
taxon. Recomputed per healthy sample from tables/genus_counts_long.tsv:
  kraken rule'  kraken_reads >= 10 and kraken_reads / (N_kraken - removed kraken reads) >= 1%
  merged rule'  merged_reads >= 10 and merged_reads / (N_merged - removed merged reads) >= 1%
  kaiju rule    unchanged (Kaiju's own rule on Kaiju's own counts; detected_by kaiju/kraken+kaiju;
                Kaiju's denominator is not in this folder's tables, so this part is held fixed,
                which can only under-count new detections)
  detected'     any of the three; class: core >= 50%, common >= 10%, needs >= 2 detections.
With an empty removal set this must reproduce atlas/tables/atlas_genus.tsv (checked by the caller).
"""
import numpy as np
import pandas as pd

TISSUES = {"healthy_foot": "foot", "healthy_mantle": "mantle", "healthy_haemolymph": "haemolymph",
           "healthy_none": "unassigned"}


def wilson(k, n, z=1.96):
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.clip(c - h, 0, 1), np.clip(c + h, 0, 1)


def atlas(g, s, remove=frozenset(), min_reads=10, min_ra=0.01):
    s = s[s.tissue.isin(TISSUES)].copy()
    s["atlas_tissue"] = s.tissue.map(TISSUES)
    g = g[g.sample_code.isin(s.sample_code)].copy()
    rm = g.taxon_id.isin(remove)
    Nk_all = s.set_index("sample_code").N_kraken
    Nm_all = s.set_index("sample_code").N_merged
    rk = g[rm].groupby("sample_code").kraken_reads.sum()
    rmg = g[rm].groupby("sample_code").merged_reads.sum()
    Nk = Nk_all - rk.reindex(Nk_all.index, fill_value=0)
    Nm = Nm_all - rmg.reindex(Nm_all.index, fill_value=0)
    g = g[~rm]
    kr = (g.kraken_reads >= min_reads) & (g.kraken_reads / g.sample_code.map(Nk) >= min_ra)
    mr = (g.merged_reads >= min_reads) & (g.merged_reads / g.sample_code.map(Nm) >= min_ra)
    kj = g.detected_by.fillna("").isin(["kaiju", "kraken+kaiju"])
    g["det"] = kr | mr | kj
    g["rel"] = g.merged_reads / g.sample_code.map(Nm)
    g = g.merge(s[["sample_code", "atlas_tissue"]], on="sample_code")
    n_t = s.groupby("atlas_tissue").size()
    d = g[g.det]
    a = d.groupby(["atlas_tissue", "taxon_id"]).agg(n_detected=("sample_code", "size"),
                                                   sum_rel=("rel", "sum"),
                                                   median_rel_when_detected=("rel", "median")).reset_index()
    a["n_samples"] = a.atlas_tissue.map(n_t)
    a["prevalence"] = a.n_detected / a.n_samples
    a["mean_rel_abundance"] = a.sum_rel / a.n_samples
    lo, hi = wilson(a.n_detected.to_numpy(float), a.n_samples.to_numpy(float))
    a["ci_low"], a["ci_high"] = lo, hi
    enough = a.n_detected >= 2
    a["class"] = np.select([enough & (a.prevalence >= 0.5), enough & (a.prevalence >= 0.1)], ["core", "common"],
                           "rare")
    return a.drop(columns="sum_rel").rename(columns={"atlas_tissue": "tissue"}), g
