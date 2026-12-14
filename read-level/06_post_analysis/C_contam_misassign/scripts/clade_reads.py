#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# clade_reads.py
# Purpose: clade_reads.py REPORT K2CALLS_GZ TAXID OUT_IDS [MAX] [SEED]
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/clade_reads.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/clade_reads.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""clade_reads.py REPORT K2CALLS_GZ TAXID OUT_IDS [MAX] [SEED]

Read ids Kraken2 (standard-16, conf 0.05) assigned inside the clade of TAXID.
Clade = TAXID and every taxon below it in the sample's Kraken2 report tree.
Per-read calls come from verification_v3/kaiju_draw/<S>.k2calls.tsv.gz (full
per-read calls of a rerun whose report was checked byte-identical to results/05_kraken2).
Gate: per-read clade count must equal the report's clade count; otherwise exit 3.
Writes up to MAX ids (seeded random subset when there are more) and prints
"<report_clade> <perread_clade> <written>". Standard library only.
"""
import gzip
import random
import sys

rep, calls, taxid, out = sys.argv[1:5]
mx = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
seed = sys.argv[6] if len(sys.argv) > 6 else "C_contam_misassign"
clade, inside, d0, rep_n = set(), False, 0, 0
for line in open(rep):
    f = line.rstrip("\n").split("\t")
    depth = len(f[5]) - len(f[5].lstrip(" "))
    if inside and depth <= d0:
        inside = False
    if f[4] == taxid:
        inside, d0, rep_n = True, depth, int(f[1])
        clade.add(f[4])
        continue
    if inside:
        clade.add(f[4])
ids = []
with gzip.open(calls, "rt") as fh:
    for line in fh:
        r, t = line.rstrip("\n").split("\t")[:2]
        if t in clade:
            ids.append(r)
if len(ids) != rep_n:
    print(f"GATE FAIL report={rep_n} perread={len(ids)}", file=sys.stderr)
    sys.exit(3)
ids.sort()
n_all = len(ids)
if len(ids) > mx:
    ids = sorted(random.Random(f"{seed}|{taxid}").sample(ids, mx))
with open(out, "w") as fh:
    fh.write("".join(i + "\n" for i in ids))
print(rep_n, n_all, len(ids))
