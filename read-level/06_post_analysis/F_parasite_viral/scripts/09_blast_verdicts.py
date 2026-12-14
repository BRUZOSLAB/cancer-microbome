#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 09_blast_verdicts.py
# Purpose: Per-read BLAST-nt verdicts for the stringent-filter subsample.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/09_blast_verdicts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/09_blast_verdicts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Per-read BLAST-nt verdicts for the stringent-filter subsample.

For each read, take all hits with the top bitscore. Verdict:
  confirmed     every top hit is the target taxon (name match below)
  contradicted  every top hit is a non-target taxon at >= 95% identity
  mixed         top hits include target and non-target
  no_nt_hit     no hit at e <= 1e-10 (expected for genome-only regions: nt holds no WGS contigs)
  weak_other    non-target top hit below 95% identity
Writes blast/blast_reads.tsv and blast/blast_verdicts.tsv (sample x group counts).
"""
import os
import pandas as pd

F = os.environ.get("F", (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/F_parasite_viral"))
PAT = {"Perkinsus": "Perkinsus", "Marteilia": "Marteilia", "Haplosporidia": "Haplosporid|Minchinia|Bonamia|Mikrocytos",
       "Mikrocytos": "Mikrocytos", "Bonamia": "Bonamia", "BiIV1": "iridovirus", "OsHV-1": "herpesvirus|Ostreid"}
q = []
with open(f"{F}/passing_mates.fa") as fh:
    for line in fh:
        if line.startswith(">"):
            q.append(line[1:].strip())
reads = pd.DataFrame(dict(qseqid=q))
reads["sample_code"] = reads.qseqid.str.split("|").str[0]
reads["group"] = reads.qseqid.str.split("|").str[1]
cols = "qseqid sseqid pident length evalue bitscore staxids sscinames sskingdoms".split()
h = pd.read_csv(f"{F}/blast/passing_mates.nt.tsv", sep="\t", names=cols, dtype=str)
h["bitscore"] = h.bitscore.astype(float)
h["pident"] = h.pident.astype(float)
h = h[h.bitscore == h.groupby("qseqid").bitscore.transform("max")]
h["group"] = h.qseqid.str.split("|").str[1]
refs = pd.read_csv(f"{F}/references.tsv", sep="\t")
ACC = {g: set(x.accession_version) for g, x in refs.groupby("target_group")}
# taxdb predates some references (e.g. BiIV1 taxid 3406417 has no name): a hit on the reference
# accession itself also counts as target
h["is_target_acc"] = [any(a in sid for a in ACC.get(g, ())) for sid, g in zip(h.sseqid, h.group)]
h["is_target"] = [bool(pd.Series([n]).str.contains(PAT[g], case=False, regex=True).iloc[0]) for n, g in zip(h.sscinames.fillna(""), h.group)]
h["is_target"] = h.is_target | h.is_target_acc
agg = h.groupby("qseqid").agg(n_top=("is_target", "size"), n_target=("is_target", "sum"),
                              max_pident=("pident", "max"),
                              top_names=("sscinames", lambda x: ";".join(sorted(set(x.fillna(""))))[:200]))
reads = reads.merge(agg, on="qseqid", how="left")


def verdict(r):
    if pd.isna(r.n_top):
        return "no_nt_hit"
    if r.n_target == r.n_top:
        return "confirmed"
    if r.n_target > 0:
        return "mixed"
    return "contradicted" if r.max_pident >= 95 else "weak_other"


reads["verdict"] = reads.apply(verdict, axis=1)
reads.to_csv(f"{F}/blast/blast_reads.tsv", sep="\t", index=False)
v = reads.groupby(["sample_code", "group"]).verdict.value_counts().unstack(fill_value=0)
for k in ["confirmed", "contradicted", "no_nt_hit", "mixed", "weak_other"]:
    if k not in v:
        v[k] = 0
v = v.reset_index()
v["n_blasted"] = v[["confirmed", "contradicted", "no_nt_hit", "mixed", "weak_other"]].sum(1)
v = v.rename(columns={"confirmed": "n_confirmed", "contradicted": "n_contradicted", "no_nt_hit": "n_consistent_nohit",
                      "mixed": "n_mixed", "weak_other": "n_weak_other"})
v["top_nontarget_names"] = v.apply(lambda r: ";".join(
    reads[(reads.sample_code == r.sample_code) & (reads.group == r.group) & reads.verdict.isin(["contradicted", "mixed"])]
    .top_names.fillna("").value_counts().head(3).index), axis=1)
v.to_csv(f"{F}/blast/blast_verdicts.tsv", sep="\t", index=False)
print(reads.groupby("group").verdict.value_counts().unstack(fill_value=0))
