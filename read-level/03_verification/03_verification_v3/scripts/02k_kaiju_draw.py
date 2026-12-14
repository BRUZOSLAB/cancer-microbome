#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02k_kaiju_draw.py
# Purpose: Helper for 02k_kaiju_draw.sbatch: each Kaiju-only unit's reads,
#          Kraken 2's call on each, and the seeded draw.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/02k_kaiju_draw.py
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
"""02k_kaiju_draw.py — Kaiju-only units: their Kaiju reads, Kraken2's calls on them,
and the BLAST draw. The mirror image of 02_clade_reads.py.

Called by 02k_kaiju_draw.sbatch after Kraken2 has re-run with --output and its
report was found identical to results/05_kraken2. Standard library only.

  1. The sample's Kaiju-only units (units/kaiju_only_units.tsv): taxa Kaiju detects
     under the atlas rule that Kraken2 does not.
  2. Streams Kaiju's per-read calls; a read belongs to a unit when the unit taxid is
     in the call's lineage (the shared taxdump, as 01b_kaiju_units.py counted it).
     Gate: reads per unit == the unit's count in kaiju_only_units.tsv, or exit 1.
  3. Kraken2's call for every member read (taxid, or 0 when Kraken2 left the pair
     unclassified) -> <S>.kk2reads.tsv.gz. This is the Kraken2 leg's input.
  4. Up to N_DRAW reads per unit for BLAST, seeded "v3k|<sample>|<rank>|<taxid>" over
     the sorted read ids, so a rerun draws the same reads.

Usage : 02k_kaiju_draw.py <sample> <kaiju.C.tsv.gz> <kraken_classified.tsv> <outdir> [n_draw=20]
Output: <outdir>/<S>.kk2reads.tsv.gz  read_id kaiju_taxid kraken_taxid   (reads in any unit)
        <outdir>/<S>.kdcheck.tsv      rank taxid unit_reads perread_reads n_drawn
        <outdir>/<S>.blastq.map.tsv   sample rank taxid read_id  (the draw)
        <outdir>/<S>.blastq.ids       distinct read ids to fetch from mate 1
"""
import gzip
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

S, kaiju_c, k2_classified, out = sys.argv[1:5]
N_DRAW = int(sys.argv[5]) if len(sys.argv) > 5 else 20
V = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TX = vc.Taxonomy(f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip())

units = []  # (rank, taxid, unit reads)
with open(f"{V}/units/kaiju_only_units.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == S:
            units.append((f[1], f[2], int(f[4])))
want = {u[1] for u in units}

members = {(r, t): [] for r, t, _ in units}
kaiju_of = {}
lin_hits = {}  # kaiju taxid -> units it falls in (cached per taxid)
with gzip.open(kaiju_c, "rt") as fh:
    for line in fh:
        rid, tid = line.rstrip("\n").split("\t")
        us = lin_hits.get(tid)
        if us is None:
            lin = set(TX.lineage(tid))
            us = [(r, t) for r, t, _ in units if t in lin] if want & lin else []
            lin_hits[tid] = us
        if us:
            kaiju_of[rid] = tid
            for u in us:
                members[u].append(rid)

kraken_of = {}
with open(k2_classified) as fh:
    for line in fh:
        rid, tid = line.rstrip("\n").split("\t")
        if rid in kaiju_of:
            kraken_of[rid] = tid

bad, draw = [], {}
with open(f"{out}/{S}.kdcheck.tsv.tmp", "w") as ck:
    ck.write("rank\ttaxid\tunit_reads\tperread_reads\tn_drawn\n")
    for rank, tid, n_unit in units:
        ids = sorted(members[(rank, tid)])
        rng = random.Random(f"v3k|{S}|{rank}|{tid}")
        pick = ids if len(ids) <= N_DRAW else rng.sample(ids, N_DRAW)
        draw[(rank, tid)] = sorted(pick)
        ck.write(f"{rank}\t{tid}\t{n_unit}\t{len(ids)}\t{len(pick)}\n")
        if len(ids) != n_unit:
            bad.append(f"{rank}:{tid} unit={n_unit} per-read={len(ids)}")
if bad:
    sys.exit(f"REFUSING {S}: per-read Kaiju counts differ from kaiju_only_units.tsv: {bad[:5]}")

with gzip.open(f"{out}/{S}.kk2reads.tsv.gz.tmp", "wt", compresslevel=6) as kr:
    for rid in sorted(kaiju_of):
        kr.write(f"{rid}\t{kaiju_of[rid]}\t{kraken_of.get(rid, '0')}\n")
with open(f"{out}/{S}.blastq.map.tsv.tmp", "w") as mp:
    mp.write("sample\trank\ttaxid\tread_id\n")
    for (rank, tid), ids in draw.items():
        for r in ids:
            mp.write(f"{S}\t{rank}\t{tid}\t{r}\n")
with open(f"{out}/{S}.blastq.ids.tmp", "w") as fh:
    fh.write("".join(f"{r}\n" for r in sorted({r for ids in draw.values() for r in ids})))
for ext in ("kk2reads.tsv.gz", "kdcheck.tsv", "blastq.map.tsv", "blastq.ids"):
    os.replace(f"{out}/{S}.{ext}.tmp", f"{out}/{S}.{ext}")
print(f"{S}: {len(units)} Kaiju-only units, {sum(len(v) for v in draw.values())} draws")
