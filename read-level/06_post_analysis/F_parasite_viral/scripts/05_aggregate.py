#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 05_aggregate.py
# Purpose: T10/T11 aggregation: stringent read filter -> per-sample pair counts
#          -> detection rule.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/05_aggregate.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/05_aggregate.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T10/T11 aggregation: stringent read filter -> per-sample pair counts -> detection rule.

Stringent mate filter (all must hold):
  identity >= 0.95 over the alignment, query cover >= 0.80 of the 150-bp read,
  trinucleotide entropy >= ENT_MIN bits (drops microsatellite / low-complexity reads),
  best alignment unique to ONE target group (n_groups_at_best == 1),
  no decoy (cockle rDNA/mito) alignment scoring >= the best target alignment,
  alignment start not inside a masked panel region (refs/panel_mask.tsv: Kraken2 non-target
  windows, host-shared tiles, pure-cockle-control hits).
Pair rule: a read pair counts for group G if >=1 mate passes for G and no mate passes for
another group or is decoy-best.

Writes per_sample_counts.tsv (sample x group) and passing_mates.fa (BLAST subsample: up to
CAP mates per sample x group).
"""
import glob, gzip, os, sys
import numpy as np
import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
F = f"{ROOT}/analysis_20261016/F_parasite_viral"
ID_MIN, QCOV_MIN, ENT_MIN, CAP = 0.95, 0.80, float(os.environ.get("ENT_MIN", 4.5)), 30
GROUPS = ["Perkinsus", "Marteilia", "Haplosporidia", "Mikrocytos", "Bonamia", "BiIV1", "OsHV-1"]

md = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t")
contigs = pd.read_csv(f"{F}/refs/panel_contigs.tsv", sep="\t").set_index("contig")
# masked panel regions (12_mask.py): Kraken2 non-target windows, host-shared tiles, pure-cockle hits
mask = pd.read_csv(f"{F}/refs/panel_mask.tsv", sep="\t")
MASK = {c: (g.start.values, g.end.values) for c, g in mask.groupby("contig")}


def masked(contigs, pos):
    out = np.zeros(len(pos), bool)
    for i, (c, p) in enumerate(zip(contigs, pos)):
        if c in MASK:
            st, en = MASK[c]
            j = np.searchsorted(st, p, side="right") - 1
            out[i] = j >= 0 and p <= en[j]
    return out
rrna_acc = set(pd.read_csv(f"{F}/references.tsv", sep="\t").query("~sequence_type.str.startswith('genome')",
                                                                    engine="python").accession_version)

rows, vcov, fa = [], [], open(f"{F}/passing_mates.fa", "w")
for s in md.sample_code:
    p = f"{F}/maps/{s}.mates.tsv.gz"
    if not os.path.exists(p):
        rows += [dict(sample_code=s, mapped=False, group=g, pairs=np.nan) for g in GROUPS]
        continue
    big = os.path.getsize(p) > 3e8
    m = pd.read_csv(p, sep="\t", dtype={"qname": str}, usecols=(lambda c: c != "seq") if big else None)
    base = dict(sample_code=s, mapped=True, n_mates_prefilter=len(m))
    if len(m):
        m["contam_contig"] = masked(m.best_contig.values, m.best_pos.values)
        m["decoy_best"] = m.best_decoy_AS >= m.best_AS
        m["pass"] = ((m.best_ident >= ID_MIN) & (m.best_qcov >= QCOV_MIN) & (m.entropy3 >= ENT_MIN)
                     & (m.n_groups_at_best == 1) & ~m.decoy_best & ~m.contam_contig)
        m["acc"] = m.best_contig.str.split("__").str[1]
        m["is_rrna_ref"] = m.acc.isin(rrna_acc)
        # pair-level resolution
        bad = set(m.loc[m.decoy_best, "qname"])
        pm = m[m["pass"] & ~m.qname.isin(bad)]
        ng = pm.groupby("qname").best_group.nunique()
        pm = pm[pm.qname.isin(ng[ng == 1].index)]
        base["n_pairs_conflicting_groups"] = int((ng > 1).sum())
        base["n_mates_fail_identity_cover"] = int(((m.best_ident < ID_MIN) | (m.best_qcov < QCOV_MIN)).sum())
        base["n_mates_low_complexity"] = int((m.entropy3 < ENT_MIN).sum())
        base["n_mates_decoy_best"] = int(m.decoy_best.sum())
        base["n_mates_contam_contig"] = int(m.contam_contig.sum())
    else:
        pm = m
    for g in GROUPS:
        x = pm[pm.best_group == g] if len(pm) else pm
        pairs = x.qname.nunique() if len(x) else 0
        r = dict(base, group=g, pairs=pairs)
        if pairs:
            r["mates"] = len(x)
            r["distinct_contigs"] = x.best_contig.nunique()
            r["distinct_10kb_bins"] = (x.best_contig + ":" + (x.best_pos // 10000).astype(str)).nunique()
            r["distinct_1kb_bins"] = (x.best_contig + ":" + (x.best_pos // 1000).astype(str)).nunique()
            if g in ("BiIV1", "OsHV-1") and pairs >= 10:
                cov = (x.best_pos // 1000).value_counts().sort_index()
                for b, n in cov.items():
                    vcov.append((s, g, int(b), int(n)))
            r["pairs_rrna_refs_only"] = int(x.groupby("qname").is_rrna_ref.all().sum())
            r["median_identity"] = float(x.best_ident.median())
            sp = x.groupby("best_species").qname.nunique().sort_values(ascending=False)
            r["species_split"] = ";".join(f"{k}:{v}" for k, v in sp.items())
            sub = x.drop_duplicates("qname").sample(n=min(CAP, pairs), random_state=1)
            if big:  # fetch sequences of the subsample only
                key = set(zip(sub.qname, sub.mate))
                seqs = {}
                for ch in pd.read_csv(p, sep="\t", dtype={"qname": str}, usecols=["qname", "mate", "seq"], chunksize=2_000_000):
                    k = ch[[(a, b) in key for a, b in zip(ch.qname, ch.mate)]]
                    seqs.update({(a, b): c for a, b, c in zip(k.qname, k.mate, k.seq)})
                sub = sub.assign(seq=[seqs.get((a, b), "N") for a, b in zip(sub.qname, sub.mate)])
            for t in sub.itertuples():
                fa.write(f">{s}|{g}|{t.qname}/{t.mate}|{t.best_contig}\n{t.seq}\n")
        rows.append(r)
fa.close()
pd.DataFrame(vcov, columns=["sample_code", "group", "bin_1kb", "mates"]).to_csv(f"{F}/virus_coverage_1kb.tsv", sep="\t", index=False)
out = pd.DataFrame(rows)
out.to_csv(f"{F}/per_sample_counts.tsv", sep="\t", index=False)
print(out.groupby("group").pairs.agg(["sum", lambda v: (v > 0).sum(), lambda v: (v >= 10).sum()]))
print("samples mapped:", out.drop_duplicates("sample_code").mapped.sum())
