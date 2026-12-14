#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 14_assembly_summary.py
# Purpose: Summarise MEGAHIT contigs vs the BiIV1 reference (PQ846775.1,
#          179,695 bp). Writes biiv1_assembly_check.tsv. geNomad/CheckV were
#          not available: completeness = reference breadth covered by contigs
#          (union of aligned reference intervals), identity = length-weighted
#          pident.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/14_assembly_summary.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/14_assembly_summary.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Summarise MEGAHIT contigs vs the BiIV1 reference (PQ846775.1, 179,695 bp).
Writes biiv1_assembly_check.tsv. geNomad/CheckV were not available: completeness = reference
breadth covered by contigs (union of aligned reference intervals), identity = length-weighted pident."""
import os
import pandas as pd

F = os.environ.get("F", (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/F_parasite_viral"))
REF = 179695
md = pd.read_csv(f"{F}/parasite_screen_per_sample.tsv", sep="\t").query("group == 'BiIV1'").set_index("sample_code")
rows = []
for s in open(f"{F}/assembly/samples_biiv1.txt").read().split():
    d = f"{F}/assembly/{s}"
    r = dict(sample_code=s, disease_status=md.disease_status.get(s), tissue_name=md.tissue_name.get(s),
             dna_prep=md.dna_prep.get(s), location_name=md.location_name.get(s), screen_pairs=md.pairs.get(s))
    if not os.path.exists(f"{d}/contigs_vs_BiIV1.tsv"):
        r["status"] = "assembly missing"
        rows.append(r)
        continue
    r["mode"] = open(f"{d}/mode.txt").read().split()[1]
    st = pd.read_csv(f"{d}/contigs.stats.tsv", sep=r"\s+")
    r["n_contigs_total"] = int(str(st.num_seqs.iloc[0]).replace(",", ""))
    h = pd.read_csv(f"{d}/contigs_vs_BiIV1.tsv", sep="\t", header=None,
                    names="qseqid qlen sseqid pident length qstart qend sstart send evalue bitscore".split())
    if h.empty:
        r.update(status="no contig aligns to BiIV1", n_biiv1_contigs=0, ref_breadth_frac=0.0)
        rows.append(r)
        continue
    iv = sorted((min(a, b), max(a, b)) for a, b in zip(h.sstart, h.send))
    cov, cs, ce = 0, None, None
    for a, b in iv:
        if cs is None or a > ce + 1:
            if cs is not None:
                cov += ce - cs + 1
            cs, ce = a, b
        else:
            ce = max(ce, b)
    cov += ce - cs + 1
    best = h.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
    r.update(n_biiv1_contigs=best.qseqid.nunique(), longest_biiv1_contig=int(best.qlen.max()),
             sum_biiv1_contig_len=int(best.qlen.sum()), ref_breadth_bp=cov, ref_breadth_frac=cov / REF,
             weighted_identity=float((h.pident * h.length).sum() / h.length.sum()),
             contig_frac_aligned=float(best.length.sum() / best.qlen.sum()))
    r["status"] = ("assembled near-complete BiIV1-like genome" if cov / REF >= 0.9 else
                   "partial BiIV1-like contigs" if cov >= 5000 else "short BiIV1-like contigs only")
    rows.append(r)
out = pd.DataFrame(rows)
out["note"] = ("geNomad/CheckV not installed: confirmation by contig identity/breadth vs PQ846775.1 only; "
               "'recruited' assemblies use reads pre-selected by mapping to BiIV1 and cannot show novelty")
out.to_csv(f"{F}/biiv1_assembly_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.drop(columns="note").to_string(index=False))
