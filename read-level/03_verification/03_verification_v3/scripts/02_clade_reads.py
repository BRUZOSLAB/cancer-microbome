#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_clade_reads.py
# Purpose: Helper for 02_kraken.sbatch: per-read clade membership for each unit
#          and the seeded draw of up to 20 reads.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/02_clade_reads.py
# ------------------------------------------------------------------------------
"""02_clade_reads.py — per-read Kraken2 calls for one sample's units + BLAST draw.

Called by 02_kraken.sbatch after Kraken2 has re-run with --output and its report
was found identical to results/05_kraken2. Standard library only.

  1. For every unit of the sample (units.tsv), the taxids of its clade in the
     report tree (v3common.clade_taxids).
  2. Streams the classified per-read calls (read_id <TAB> taxid, 'C' lines only)
     and keeps the reads whose taxid lies in any unit clade.
  3. Gate: for every unit, reads found per-read == the report's clade count.
     Any difference -> exit 1 (the per-read output does not match the report).
  4. Draws up to N_DRAW reads per unit for BLAST. Seed = the string
     "v3|<sample>|<rank>|<taxid>" (Python's str seeding is deterministic), from
     the sorted read ids, so a rerun draws the same reads.

Usage : 02_clade_reads.py <sample> <report> <classified.tsv> <units.tsv> <outdir> [n_draw=20]
Output: <outdir>/<sample>.k2reads.tsv.gz   read_id  kraken_taxid   (reads in any unit clade)
        <outdir>/<sample>.k2check.tsv      rank taxid report_clade_reads perread_clade_reads n_drawn
        <outdir>/<sample>.blastq.map.tsv   sample rank taxid read_id  (the draw)
        <outdir>/<sample>.blastq.ids       distinct read ids to fetch from mate 1
"""
import gzip
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

S, report, classified, units_tsv, out = sys.argv[1:6]
N_DRAW = int(sys.argv[6]) if len(sys.argv) > 6 else 20

units = []  # (rank, taxid, report clade reads)
with open(units_tsv) as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == S:
            units.append((f[1], f[2], int(f[4])))
clades = vc.clade_taxids(report, [u[1] for u in units])
tax2units = {}
for rank, tid, _ in units:
    for t in clades[tid]:
        tax2units.setdefault(t, []).append((rank, tid))

members = {(r, t): [] for r, t, _ in units}
tmp = f"{out}/{S}.k2reads.tsv.gz.tmp"
with open(classified) as fh, gzip.open(tmp, "wt", compresslevel=6) as kr:
    for line in fh:
        rid, tid = line.rstrip("\n").split("\t")
        us = tax2units.get(tid)
        if us:
            kr.write(f"{rid}\t{tid}\n")
            for u in us:
                members[u].append(rid)

bad = []
draw = {}
with open(f"{out}/{S}.k2check.tsv.tmp", "w") as ck:
    ck.write("rank\ttaxid\treport_clade_reads\tperread_clade_reads\tn_drawn\n")
    for rank, tid, n_rep in units:
        ids = sorted(members[(rank, tid)])
        rng = random.Random(f"v3|{S}|{rank}|{tid}")
        pick = ids if len(ids) <= N_DRAW else rng.sample(ids, N_DRAW)
        draw[(rank, tid)] = sorted(pick)
        ck.write(f"{rank}\t{tid}\t{n_rep}\t{len(ids)}\t{len(pick)}\n")
        if len(ids) != n_rep:
            bad.append(f"{rank}:{tid} report={n_rep} per-read={len(ids)}")
if bad:
    sys.exit(f"REFUSING {S}: per-read clade counts differ from the report: {bad[:5]}")

with open(f"{out}/{S}.blastq.map.tsv.tmp", "w") as mp:
    mp.write("sample\trank\ttaxid\tread_id\n")
    for (rank, tid), ids in draw.items():
        for r in ids:
            mp.write(f"{S}\t{rank}\t{tid}\t{r}\n")
with open(f"{out}/{S}.blastq.ids.tmp", "w") as fh:
    fh.write("".join(f"{r}\n" for r in sorted({r for ids in draw.values() for r in ids})))
for ext in ("k2reads.tsv.gz", "k2check.tsv", "blastq.map.tsv", "blastq.ids"):
    os.replace(f"{out}/{S}.{ext}.tmp", f"{out}/{S}.{ext}")
print(f"{S}: {len(units)} units, {sum(len(v) for v in draw.values())} draws")
