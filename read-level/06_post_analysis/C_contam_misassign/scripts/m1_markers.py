#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# m1_markers.py
# Purpose: marker proteins and rRNA genes of one reference genome
#          (refs/genomes/<ACC>/genome.fna + RefSeq GFF), for MAG quality checks
#          by tblastn/blastn. Markers: ribosomal proteins (rpl*/rps*/rpm*) and
#          rpoB rpoC gyrB recA dnaK infB, first CDS per gene name (single-copy
#          in bacteria). rRNA: one 16S and one 23S sequence. Writes
#          OUTPREFIX.markers.faa and OUTPREFIX.rrna.fna. Standard library only.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/m1_markers.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m1_markers.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""m1_markers.py ACC OUTPREFIX - marker proteins and rRNA genes of one reference genome
(refs/genomes/<ACC>/genome.fna + RefSeq GFF), for MAG quality checks by tblastn/blastn.
Markers: ribosomal proteins (rpl*/rps*/rpm*) and rpoB rpoC gyrB recA dnaK infB, first CDS per
gene name (single-copy in bacteria). rRNA: one 16S and one 23S sequence.
Writes OUTPREFIX.markers.faa and OUTPREFIX.rrna.fna. Standard library only.
"""
import re
import sys
from pathlib import Path

acc, out = sys.argv[1], sys.argv[2]
C = Path(__file__).resolve().parent.parent
seqs, name = {}, None
for l in open(C / f"refs/genomes/{acc}/genome.fna"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
b = "TCAG"
TAB = dict(zip([x + y + z for x in b for y in b for z in b],
               "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
comp = str.maketrans("ACGTN", "TGCAN")
keep = re.compile(r"^(rp[lsm][A-Z]|rpoB|rpoC|gyrB|recA|dnaK|infB)$")
seen, rr = set(), {}
fa = open(f"{out}.markers.faa", "w")
for l in open(C / f"refs/genomes/{acc}/genome.gff"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    g = re.search(r"(?:^|;)gene=([^;]+)", f[8])
    s, e = int(f[3]), int(f[4])
    nt = seqs.get(f[0], "")[s - 1:e]
    if f[6] == "-":
        nt = nt.translate(comp)[::-1]
    if f[2] == "CDS" and g and keep.match(g.group(1)) and g.group(1) not in seen and "pseudo=true" not in f[8]:
        seen.add(g.group(1))
        p = "".join(TAB.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).rstrip("*")
        if "*" not in p:
            fa.write(f">{g.group(1)}\n{p}\n")
    if f[2] == "rRNA":
        prod = re.search(r"product=([^;]+)", f[8])
        prod = prod.group(1) if prod else ""
        for k in ("16S", "23S"):
            if k in prod and k not in rr and len(nt) > (1200 if k == "16S" else 2500):
                rr[k] = nt
fa.close()
with open(f"{out}.rrna.fna", "w") as fh:
    for k, v in rr.items():
        fh.write(f">{k}\n{v}\n")
print(acc, len(seen), "markers;", "rRNA:", ",".join(rr))
