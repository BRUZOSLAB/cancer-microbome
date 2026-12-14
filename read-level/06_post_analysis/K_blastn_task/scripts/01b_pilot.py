#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01b_pilot.py
# Purpose: pilot query set: 5 random detections per genus (seed 11), all reads
#          of each unit. Detections are drawn among those with BLAST reads; a
#          detection keeps both its Kraken2 and Kaiju-only units. Outputs:
#          pilot/queries.tsv, pilot/chunks/pilot_NNN.fa (200 reads each),
#          pilot/chunks.txt
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/K_blastn_task" && python scripts/01b_pilot.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/K_blastn_task/scripts/01b_pilot.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""01b_pilot.py - pilot query set: 5 random detections per genus (seed 11), all reads of each unit.
Detections are drawn among those with BLAST reads; a detection keeps both its Kraken2 and Kaiju-only units.
Outputs: pilot/queries.tsv, pilot/chunks/pilot_NNN.fa (200 reads each), pilot/chunks.txt
"""
import os
from pathlib import Path
import pandas as pd
OUT = Path((os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/K_blastn_task"))
q = pd.read_csv(OUT / "queries.tsv", sep="\t")
det = q[["sample", "taxid"]].drop_duplicates()
pick = pd.concat([g.sample(min(5, len(g)), random_state=11) for _, g in det.groupby("taxid")])
p = q.merge(pick, on=["sample", "taxid"])
P = OUT / "pilot"; (P / "chunks").mkdir(parents=True, exist_ok=True)
p.to_csv(P / "queries.tsv", sep="\t", index=False)
seq = {}
for fa in sorted((OUT / "chunks").glob("*.fa")):
    it = iter(open(fa).read().split("\n"))
    for h in it:
        if h.startswith(">"):
            seq[h[1:]] = next(it)
ids, names = list(p.qid), []
for i in range(0, len(ids), 200):
    n = f"pilot_{i // 200 + 1:03d}"; names.append(n)
    (P / "chunks" / f"{n}.fa").write_text("".join(f">{k}\n{seq[k]}\n" for k in ids[i:i + 200]))
(P / "chunks.txt").write_text("\n".join(names) + "\n")
print(len(p), "reads,", len(pick), "detections,", len(names), "chunks")
print(p.groupby(["taxid", "set"]).size().to_string())
print(p.category.value_counts().to_string())
