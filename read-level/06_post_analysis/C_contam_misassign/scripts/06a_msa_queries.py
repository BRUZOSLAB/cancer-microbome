#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06a_msa_queries.py
# Purpose: protein queries for the Renibacterium msa/p57 test.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/06a_msa_queries.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/06a_msa_queries.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""06a_msa_queries.py - protein queries for the Renibacterium msa/p57 test.

msa/p57 proteins: verification_v2/panel/msa_protein.fa (CAA78165.1, AAX85452.1, AAX85451.1,
prf 1904211A; NCBI, used by verification_v2 to locate the two msa copies).
Controls: single-copy housekeeping proteins of R. salmoninarum ATCC 33209
(GCF_000018885.1), translated here from the genome + RefSeq GFF CDS coordinates:
dnaA gyrB recA rpoB dnaK tuf atpD (groL has two copies and is left out).
Writes refs/msa_test/queries.faa and refs/msa_test/queries.tsv (id, kind, length_aa).
"""
import re
import sys
from pathlib import Path

C = Path(__file__).resolve().parent.parent
ROOT = C.parent.parent
acc = "GCF_000018885.1"
seq = "".join(l.strip() for l in open(C / f"refs/genomes/{acc}/genome.fna") if not l.startswith(">"))
bases = "TCAG"
codons = [a + b + c for a in bases for b in bases for c in bases]
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TAB = dict(zip(codons, aas))
comp = str.maketrans("ACGTN", "TGCAN")
want = {"dnaA", "gyrB", "recA", "rpoB", "dnaK", "tuf", "atpD"}
out = C / "refs/msa_test"
out.mkdir(parents=True, exist_ok=True)
fa, tsv = open(out / "queries.faa", "w"), open(out / "queries.tsv", "w")
tsv.write("id\tkind\tlength_aa\n")
seen = set()
for line in open(C / f"refs/genomes/{acc}/genome.gff"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    g = re.search(r"(?:^|;)gene=([^;]+)", f[8])
    if not g or g.group(1) not in want or g.group(1) in seen:
        continue
    seen.add(g.group(1))
    s, e = int(f[3]), int(f[4])
    nt = seq[s - 1:e]
    if f[6] == "-":
        nt = nt.translate(comp)[::-1]
    prot = "".join(TAB.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).rstrip("*")
    fa.write(f">ctrl_{g.group(1)}\n{prot}\n")
    tsv.write(f"ctrl_{g.group(1)}\tcontrol\t{len(prot)}\n")
name = None
prots = {}
for line in open(ROOT / "verification_v2/panel/msa_protein.fa"):
    if line.startswith(">"):
        name = "msa_" + re.sub(r"[^A-Za-z0-9_.]", "_", line[1:].split()[0])
        prots[name] = ""
    else:
        prots[name] += line.strip()
for k, v in prots.items():
    fa.write(f">{k}\n{v}\n")
    tsv.write(f"{k}\tmsa\t{len(v)}\n")
fa.close(); tsv.close()
print(open(out / "queries.tsv").read())
missing = want - seen
if missing:
    print("missing controls:", missing, file=sys.stderr)
