#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01_prep.py
# Purpose: queries for the blastn-task re-run of the six 'unconfirmed' foot
#          genera.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/K_blastn_task" && python scripts/01_prep.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/K_blastn_task/scripts/01_prep.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""01_prep.py - queries for the blastn-task re-run of the six 'unconfirmed' foot genera.

Takes the exact reads already searched with megablast (verification_v3), for every healthy-foot detection
of the six genera on the foot claims slide: Spirochaeta, Treponema, Deinococcus, Paraclostridium,
Clostridium, Colwellia. Both query sets: Kraken2 units (verification_v3/blast, qid Q...) and
Kaiju-only units (verification_v3/blast_kaiju, qid K...).
Outputs (K_blastn_task/):
  queries.tsv          set, sample, taxid, read_id, qid, megablast category (from the original run)
  chunks/chunk_NNN.fa  query sequences, copied byte for byte from the original chunk files
  megablast_hits.tsv.gz the original megablast hit lines for these qids (for the scoring check)
"""
import os
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
V = R / "verification_v3"
OUT = R / "analysis_20261016/K_blastn_task"
G = ["Spirochaeta", "Treponema", "Deinococcus", "Paraclostridium", "Clostridium", "Colwellia"]
CHUNK = 250

d = pd.read_csv(R / "atlas/tables/detections_genus_long.tsv", sep="\t", low_memory=False)
sa = pd.read_csv(R / "analysis_20261016/C_contam_misassign/tables/samples_all.tsv", sep="\t")
hf = set(sa[sa.tissue == "healthy_foot"].sample_code)
x = d[d.detected & d.taxon_name.isin(G) & d.sample_code.isin(hf)]
keys = set(zip(x.sample_code, x.taxon_id))

parts = []
for qset, conf in (("blast", "confirmation"), ("blast_kaiju", "confirmation_kaiju")):
    b = pd.read_csv(V / conf / "blast_reads.tsv.gz", sep="\t")
    b = b[(b["rank"] == "genus").to_numpy() & np.array([k in keys for k in zip(b["sample"], b.taxid)], bool)]
    parts.append(b.assign(set=qset)[["set", "sample", "taxid", "read_id", "qid", "category"]])
q = pd.concat(parts, ignore_index=True)
assert q.qid.is_unique
q.to_csv(OUT / "queries.tsv", sep="\t", index=False)

want = {s: set(g.qid) for s, g in q.groupby("set")}
seqs, hits = {}, []
for qset, ids in want.items():
    for fa in sorted((V / qset / "chunks").glob("*.fa")):
        name = None
        for line in open(fa):
            if line.startswith(">"):
                name = line[1:].strip()
                keep = name in ids
            elif keep:
                seqs[name] = line.strip()
    for t in sorted((V / qset / "out").glob("*.tsv.gz")):
        with gzip.open(t, "rt") as fh:
            hits += [ln for ln in fh if ln.split("\t", 1)[0] in ids]
missing = set(q.qid) - set(seqs)
assert not missing, f"{len(missing)} queries without a sequence"

(OUT / "chunks").mkdir(exist_ok=True)
ids = list(q.qid)
names = []
for i in range(0, len(ids), CHUNK):
    n = f"chunk_{i // CHUNK + 1:03d}"
    names.append(n)
    with open(OUT / "chunks" / f"{n}.fa", "w") as fh:
        fh.writelines(f">{k}\n{seqs[k]}\n" for k in ids[i:i + CHUNK])
(OUT / "chunks.txt").write_text("\n".join(names) + "\n")
with gzip.open(OUT / "megablast_hits.tsv.gz", "wt") as fh:
    fh.writelines(hits)
print(len(q), "queries;", q.groupby("set").size().to_dict(), ";", len(names), "chunks;", len(hits), "megablast hit lines")
print(q.groupby("set").category.value_counts().to_string())
