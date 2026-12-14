#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# species_summary.py
# Purpose: per genus: mates aligned to GTDB representatives, best species,
#          identity, and breadth on the best genome. PAF columns: q ql qs qe st
#          t tl ts te m bl mq.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/species_summary.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/species_summary.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""species_summary.py DIR NAMES.tsv - per genus: mates aligned to GTDB representatives, best species,
identity, and breadth on the best genome. PAF columns: q ql qs qe st t tl ts te m bl mq."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
D = Path(sys.argv[1])
names = pd.read_csv(sys.argv[2], sep="\t", header=None, names=["acc", "species"]).set_index("acc").species
rows = []
for f in sorted(D.glob("*.paf")):
    genus, sample = f.stem.split("__")
    p = pd.read_csv(f, sep="\t", header=None, usecols=range(12), names=["q", "ql", "qs", "qe", "st", "t", "tl", "ts", "te", "m", "bl", "mq"])
    n_all = int((D / f"{genus}__{sample}.n").read_text().split()[0])
    p = p[(p.qe - p.qs) >= 0.8 * p.ql].copy()
    p["id"] = p.m / p.bl
    p["acc"] = p.t.str.split("|").str[0]
    p = p.sort_values("m", ascending=False).drop_duplicates(["q"])
    p["sp"] = p.acc.map(names)
    c = p.groupby("sp").agg(mates=("q", "size"), med_id=("id", "median"), ge99=("id", lambda v: (v >= .99).mean()))
    c = c.sort_values("mates", ascending=False).head(4)
    rows.append(dict(genus=genus, sample=sample, input_mates=n_all, aligned=len(p), frac=round(len(p) / max(n_all, 1), 3),
                     median_id=round(float(p.id.median()), 4), share_ge99=round(float((p.id >= .99).mean()), 3),
                     top=" | ".join(f"{k} {int(v.mates)} ({v.med_id * 100:.1f}%)" for k, v in c.iterrows())))
    if len(c):
        b = p[p.sp == c.index[0]]
        cov = sum(len({int(x) // 1000 for x in x_.ts}) for _, x_ in b.groupby("t"))
        glen = b.groupby("t").tl.first().sum()
        rows[-1]["breadth_1kb_on_hit_contigs"] = round(cov / (glen / 1000), 3)
t = pd.DataFrame(rows)
t.to_csv(D / "species_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 260, "display.max_colwidth", 150, "display.max_columns", 20)
print(t.to_string(index=False))
