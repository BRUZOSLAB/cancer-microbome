#!/usr/bin/env python
# ------------------------------------------------------------------------------
# m3_bin.py
# Purpose: conservative read-label binning of one MEGAHIT assembly (no binner
#          installed).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/m3_bin.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m3_bin.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""m3_bin.py GROUPDIR - conservative read-label binning of one MEGAHIT assembly (no binner installed).

Inputs in GROUPDIR: asm/final.contigs.fa, map.tsv (read, contig per primary mapped mate),
T.ids (reads Kraken2 placed in the target genus clade), U.ids (unclassified margin).
Bin rule: contigs >= 1,000 bp with >= 3 target-assigned mates and target share
n_T / (n_T + n_U) >= 0.5, then a coverage filter: depth within 0.2x-5x of the
target-weighted median depth of those contigs.
Writes bin.fa, contigs.tsv (every contig with its counts and bin decision), bin_stats.tsv.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(sys.argv[1])
seqs, name = {}, None
for l in open(D / "asm/final.contigs.fa"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
c = pd.DataFrame({"contig": list(seqs), "length": [len(v) for v in seqs.values()],
                  "gc": [(v.count("G") + v.count("C")) / max(len(v), 1) for v in seqs.values()]})
T = set(open(D / "T.ids").read().split())
m = pd.read_csv(D / "map.tsv", sep="\t", header=None, names=["read", "contig"])
m["lab"] = np.where(m.read.isin(T), "T", "U")
cnt = m.groupby(["contig", "lab"]).size().unstack(fill_value=0).reindex(columns=["T", "U"], fill_value=0)
c = c.merge(cnt, left_on="contig", right_index=True, how="left").fillna({"T": 0, "U": 0})
c["mates"] = c["T"] + c["U"]
c["depth"] = c.mates * 150 / c.length
c["t_share"] = c["T"] / c.mates.where(c.mates > 0)
cand = (c.length >= 1000) & (c["T"] >= 3) & (c.t_share >= 0.5)
if cand.any():
    x = c[cand]
    w = np.repeat(x.depth.to_numpy(), x["T"].astype(int).to_numpy())
    med = float(np.median(w))
    c["in_bin"] = cand & (c.depth >= 0.2 * med) & (c.depth <= 5 * med)
else:
    med = float("nan")
    c["in_bin"] = False
c.to_csv(D / "contigs.tsv", sep="\t", index=False)
b = c[c.in_bin].sort_values("length", ascending=False)
with open(D / "bin.fa", "w") as fh:
    for k in b.contig:
        fh.write(f">{k}\n{seqs[k]}\n")
L = b.length.to_numpy()
n50 = int(L[np.searchsorted(np.cumsum(L), L.sum() / 2)]) if len(L) else 0
tot_T = len(T)
stats = dict(group=D.name, contigs_total=len(c), asm_length=int(c.length.sum()), bin_contigs=len(b),
             bin_length=int(L.sum()), bin_n50=n50, bin_max_contig=int(L.max()) if len(L) else 0,
             bin_gc=float((b.gc * b.length).sum() / L.sum()) if len(L) else np.nan,
             bin_median_depth=med, target_mates_input=tot_T,
             target_mates_in_bin=int(b["T"].sum()),
             share_target_mates_binned=float(b["T"].sum() / max(int(m.lab.eq("T").sum()), 1)),
             target_mates_mapped=int(m.lab.eq("T").sum()))
pd.DataFrame([stats]).to_csv(D / "bin_stats.tsv", sep="\t", index=False)
print(stats)
