#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 07_blast_hit_groups.py
# Purpose: Per genus, group BLAST hits by the kind of organism hit (bacteria,
#          animal, ...).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/07_blast_hit_groups.py
# ------------------------------------------------------------------------------
"""07_blast_hit_groups.py — what the BLAST hits of each genus actually are.

BLAST 'no_hit' is never evidence against a taxon. But when a taxon's reads DO hit
nt, the kind of organism they hit is evidence about the taxon. Kaiju-only
Streptococcus and Marinifilum reads, for example, mostly hit trematodes
(Himasthla, a cockle parasite; Opisthorchis, Schistosoma) and other animals:
animal DNA that protein search placed on a bacterial protein.

For every genus (by current NCBI name; species roll up to their genus) and each
round separately (kraken_units = confirmation/, kaiju_only_units =
confirmation_kaiju/; a genus can be real in one and an artefact in the other, as
Streptococcus is), each BLASTed read with a hit is put in one group
by its best hits: Bacteria, Archaea, Viruses, Platyhelminthes, Mollusca, other
animal, plant, fungus, other eukaryote, mixed.

Output: verification_v3/tables/blast_hit_groups_by_genus.tsv
        genus round reads_blasted reads_with_hit <one column per group> share_animal
The atlas flags a genus `animal_dna` when, in either round, >= 20 reads have a hit
and >= 50% of them are animal (Metazoa): annotation only, nothing is removed.
Usage : python3 07_blast_hit_groups.py [ARCHIVE_ROOT]
"""
import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

A = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v3"
TX = vc.Taxonomy(f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip())
GROUPS = [("Platyhelminthes", "6157"), ("Mollusca", "6447"), ("other animal", "33208"), ("Bacteria", "2"),
          ("Archaea", "2157"), ("Viruses", "10239"), ("plant", "33090"), ("fungus", "4751"),
          ("other eukaryote", "2759")]
ANIMAL = {"Platyhelminthes", "Mollusca", "other animal"}


def group_of(tid):
    lin = TX.lineage(tid)
    for name, t in GROUPS:
        if t in lin:
            return name
    return "other"


def genus_name(tid):
    if tid == vc.ARCO_FAMILY:
        return "Arcobacteraceae"
    T = TX.resolve(tid)
    g = TX.at_rank(T, "genus") if T else None
    return TX.name.get(g, "") if g else ""


counts = defaultdict(Counter)
cache_g, cache_h = {}, {}
for d, rnd in (("confirmation", "kraken_units"), ("confirmation_kaiju", "kaiju_only_units")):
    with gzip.open(f"{V}/{d}/blast_reads.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = cache_g.setdefault(r["taxid"], genus_name(r["taxid"]))
            if not g:
                continue
            counts[(g, rnd)]["reads_blasted"] += 1
            hits = r["best_hit_taxids"]
            if not hits:
                continue
            counts[(g, rnd)]["reads_with_hit"] += 1
            if hits not in cache_h:
                gs = {group_of(t) for t in hits.split(";")}
                cache_h[hits] = gs.pop() if len(gs) == 1 else ("animal, mixed" if gs <= ANIMAL else "mixed")
            counts[(g, rnd)][cache_h[hits]] += 1

cols = [n for n, _ in GROUPS] + ["animal, mixed", "other", "mixed"]
os.makedirs(f"{V}/tables", exist_ok=True)
with open(f"{V}/tables/blast_hit_groups_by_genus.tsv", "w") as out:
    out.write("genus\tround\treads_blasted\treads_with_hit\t" + "\t".join(cols) + "\tshare_animal\n")
    for (g, rnd), c in sorted(counts.items(), key=lambda kv: -kv[1]["reads_with_hit"]):
        animal = sum(c[k] for k in ANIMAL) + c["animal, mixed"]
        share = animal / c["reads_with_hit"] if c["reads_with_hit"] else float("nan")
        out.write(f"{g}\t{rnd}\t{c['reads_blasted']}\t{c['reads_with_hit']}\t" + "\t".join(str(c[k]) for k in cols)
                  + (f"\t{share:.4f}\n" if share == share else "\tNA\n"))
print(f"{len({g for g, _ in counts})} genera -> {V}/tables/blast_hit_groups_by_genus.tsv")
