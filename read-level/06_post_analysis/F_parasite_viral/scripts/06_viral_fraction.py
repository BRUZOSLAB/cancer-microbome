#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06_viral_fraction.py
# Purpose: T11: viral fraction per sample and per tissue x disease x prep, from
#          existing classifier outputs.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/06_viral_fraction.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/06_viral_fraction.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T11: viral fraction per sample and per tissue x disease x prep, from existing classifier outputs.

Kraken2 (standard-16, confidence 0.05; results/05_kraken2/*.kraken2.report, counts are read pairs)
Kaiju   (nr_euk;                       results/07_kaiju/*.kaiju.summary.tsv, counts are read pairs)

Outputs (F_parasite_viral/):
  viral_fraction_per_sample.tsv
  viral_fraction_summary.tsv       per group: n, median/IQR of per-sample fractions, pooled fractions,
                                   share of viral reads in circular ssDNA (CRESS + Microviridae) families
  viral_top_taxa.tsv               top Kraken2 viral species by total pairs, with WGA share
NO read-level viral claims are made here: everything is unconfirmed screening.
"""
import glob, os
import numpy as np
import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
F = f"{ROOT}/analysis_20261016/F_parasite_viral"
md = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t")

# families/groups whose small circular genomes are preferentially amplified by phi29 MDA (WGA)
CIRCULAR = {"Genomoviridae", "Circoviridae", "Smacoviridae", "Microviridae", "Nanoviridae",
            "Geminiviridae", "Bacilladnaviridae", "Redondoviridae", "Anelloviridae",
            "Cressdnaviricota", "Arfiviricetes", "Repensiviricetes"}


def parse_kraken(path):
    """Return dict with totals and per-viral-species/family counts (clade counts)."""
    out = dict(total=0, unclassified=0, bacteria=0, archaea=0, eukaryota=0, viruses=0, circular=0)
    sp, fam = {}, {}
    stack = []  # (depth, name, rank)
    in_vir = False
    vir_depth = None
    circ_depth = None
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            clade, rank, taxid, raw = int(p[1]), p[3], int(p[4]), p[5]
            name = raw.strip()
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            if taxid == 0:
                out["unclassified"] = clade
            elif taxid == 1:
                out["root"] = clade
            elif taxid == 2:
                out["bacteria"] = clade
            elif taxid == 2157:
                out["archaea"] = clade
            elif taxid == 2759:
                out["eukaryota"] = clade
            if taxid == 10239:
                out["viruses"] = clade
                in_vir, vir_depth = True, depth
                continue
            if in_vir and depth <= vir_depth:
                in_vir = False
            if in_vir:
                if circ_depth is not None and depth <= circ_depth:
                    circ_depth = None
                if circ_depth is None and name in CIRCULAR:
                    circ_depth = depth
                    out["circular"] += clade
                if rank == "F":
                    fam[name] = fam.get(name, 0) + clade
                if rank == "S":
                    sp[name] = sp.get(name, 0) + clade
    out["total"] = out["unclassified"] + out.get("root", 0)
    return out, sp, fam


rows, sprows = [], []
for s in md.sample_code:
    k, sp, fam = parse_kraken(f"{ROOT}/results/05_kraken2/{s}.kraken2.report")
    ks = pd.read_csv(f"{ROOT}/results/07_kaiju/{s}.kaiju.summary.tsv", sep="\t", header=None,
                     names=["taxon", "reads"]).set_index("taxon").reads
    kj_total = int(ks.sum())
    top = max(sp.items(), key=lambda x: x[1]) if sp else ("", 0)
    topfam = max(fam.items(), key=lambda x: x[1]) if fam else ("", 0)
    rows.append(dict(sample_code=s, k2_total_pairs=k["total"], k2_classified=k["total"] - k["unclassified"],
                     k2_bacteria=k["bacteria"], k2_archaea=k["archaea"], k2_viruses=k["viruses"],
                     k2_viruses_circular_ssDNA=k["circular"],
                     k2_top_viral_species=top[0], k2_top_viral_species_pairs=top[1],
                     k2_top_viral_family=topfam[0], k2_top_viral_family_pairs=topfam[1],
                     kaiju_total_pairs=kj_total, kaiju_bacteria=int(ks.get("Bacteria", 0)),
                     kaiju_archaea=int(ks.get("Archaea", 0)), kaiju_viruses=int(ks.get("Viruses", 0))))
    for n, c in sp.items():
        sprows.append((s, n, c))

d = pd.DataFrame(rows).merge(md[["sample_code", "disease_status", "tissue_name", "dna_prep", "country_name",
                                 "location_name", "nonhost_pairs"]], on="sample_code")
d["k2_viral_frac_all"] = d.k2_viruses / d.k2_total_pairs
d["k2_viral_frac_microbial"] = d.k2_viruses / (d.k2_bacteria + d.k2_archaea + d.k2_viruses).replace(0, np.nan)
d["k2_viral_frac_microbial_excl_circular"] = (d.k2_viruses - d.k2_viruses_circular_ssDNA) / \
    (d.k2_bacteria + d.k2_archaea + d.k2_viruses - d.k2_viruses_circular_ssDNA).replace(0, np.nan)
d["kaiju_viral_frac_all"] = d.kaiju_viruses / d.kaiju_total_pairs
d["kaiju_viral_frac_microbial"] = d.kaiju_viruses / (d.kaiju_bacteria + d.kaiju_archaea + d.kaiju_viruses).replace(0, np.nan)
d["pairs_check_k2_vs_metadata"] = d.k2_total_pairs == d.nonhost_pairs
d.to_csv(f"{F}/viral_fraction_per_sample.tsv", sep="\t", index=False)


def q(x, p):
    x = x.dropna()
    return float(np.quantile(x, p)) if len(x) else np.nan


def summarise(g):
    return pd.Series(dict(
        n_samples=len(g),
        n_locations=g.location_name.nunique(),
        k2_viral_pairs=int(g.k2_viruses.sum()),
        k2_total_pairs=int(g.k2_total_pairs.sum()),
        k2_frac_all_median=q(g.k2_viral_frac_all, .5),
        k2_frac_all_q25=q(g.k2_viral_frac_all, .25), k2_frac_all_q75=q(g.k2_viral_frac_all, .75),
        k2_frac_microbial_median=q(g.k2_viral_frac_microbial, .5),
        k2_frac_microbial_q25=q(g.k2_viral_frac_microbial, .25),
        k2_frac_microbial_q75=q(g.k2_viral_frac_microbial, .75),
        k2_frac_microbial_excl_circular_median=q(g.k2_viral_frac_microbial_excl_circular, .5),
        k2_pooled_frac_microbial=g.k2_viruses.sum() / (g.k2_bacteria + g.k2_archaea + g.k2_viruses).sum(),
        k2_circular_ssDNA_share_of_viral=g.k2_viruses_circular_ssDNA.sum() / max(g.k2_viruses.sum(), 1),
        k2_n_samples_viral_ge_10pc_microbial=int((g.k2_viral_frac_microbial >= 0.10).sum()),
        kaiju_viral_pairs=int(g.kaiju_viruses.sum()),
        kaiju_frac_all_median=q(g.kaiju_viral_frac_all, .5),
        kaiju_frac_microbial_median=q(g.kaiju_viral_frac_microbial, .5),
        kaiju_frac_microbial_q25=q(g.kaiju_viral_frac_microbial, .25),
        kaiju_frac_microbial_q75=q(g.kaiju_viral_frac_microbial, .75),
        kaiju_pooled_frac_microbial=g.kaiju_viruses.sum() / (g.kaiju_bacteria + g.kaiju_archaea + g.kaiju_viruses).sum(),
    ))


parts = []
for keys, lab in [(["disease_status", "tissue_name", "dna_prep"], "tissue x disease x prep"),
                  (["disease_status", "tissue_name"], "tissue x disease"),
                  (["dna_prep"], "prep"), ([], "all")]:
    if keys:
        s = d.groupby(keys).apply(summarise).reset_index()
    else:
        s = summarise(d).to_frame().T
    s.insert(0, "stratification", lab)
    parts.append(s)
summ = pd.concat(parts, ignore_index=True)
for c in ["disease_status", "tissue_name", "dna_prep"]:
    summ[c] = summ[c].fillna("all")
summ["label"] = "UNCONFIRMED SCREENING: classifier read counts, not viral findings"
summ.to_csv(f"{F}/viral_fraction_summary.tsv", sep="\t", index=False)

sp = pd.DataFrame(sprows, columns=["sample_code", "species", "pairs"]).merge(
    md[["sample_code", "dna_prep", "tissue_name", "disease_status"]], on="sample_code")
top = sp.groupby("species").agg(total_pairs=("pairs", "sum"), n_samples=("sample_code", "nunique"),
                                n_samples_wga=("dna_prep", lambda x: int((x == "wga").sum()))).reset_index()
top["pairs_in_wga_samples"] = top.species.map(sp[sp.dna_prep == "wga"].groupby("species").pairs.sum()).fillna(0).astype(int)
top["wga_share_of_pairs"] = top.pairs_in_wga_samples / top.total_pairs
top["max_sample"] = top.species.map(sp.loc[sp.groupby("species").pairs.idxmax()].set_index("species").sample_code)
top = top.sort_values("total_pairs", ascending=False)
top.to_csv(f"{F}/viral_top_taxa.tsv", sep="\t", index=False)
print(summ[summ.stratification == "tissue x disease x prep"].to_string())
print(top.head(15).to_string())
print("pairs check k2 total == metadata nonhost_pairs:", d.pairs_check_k2_vs_metadata.value_counts().to_dict())
