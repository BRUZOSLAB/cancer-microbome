#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01b_kaiju_units.py
# Purpose: Build the units Kaiju detects on its own, with the same atlas rule
#          on Kaiju's per-read calls.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/01b_kaiju_units.py
# ------------------------------------------------------------------------------
"""01b_kaiju_units.py — the (sample, taxon) units that Kaiju detects on its own.

Kaiju (protein level) finds organisms that Kraken2 misses, so a unit list built
from Kraken2 alone leaves Kaiju's extra detections out of the atlas. This applies
the SAME atlas rule to Kaiju's own per-read calls:

  - every classified pair of verification_v3/kaiju/<S>.kaiju.C.tsv.gz, its taxid
    resolved through the one shared NCBI taxdump (merged.dmp applied)
  - microbial only: Bacteria, Archaea and Viruses. Kaiju's nr_euk index also holds
    eukaryotes, and unremoved cockle reads land on molluscs and other animals;
    Kraken2's standard-16 has no eukaryote except human (excluded there too), so
    this keeps the two methods on the same footing.
  - clade counts at genus and species rank (a read counts for every rank above
    its call); Arcobacteraceae genera merged into the family entry 2808963, as in
    the atlas; a read counts for its species only if it also counts for a genus
  - detected: >= 10 reads and >= 1% of the sample's genus-resolved microbial reads
    (Kaiju's own denominator), at both ranks

Input : verification_v3/units/samples.txt, verification_v3/kaiju/<S>.kaiju.C.tsv.gz
Output: verification_v3/units/kaiju_units.tsv       sample rank taxid name reads rel_abundance kraken_unit
        verification_v3/units/kaiju_only_units.tsv  the rows whose taxon Kraken2 does NOT detect
                                                    in that sample (kraken_unit == no): these get
                                                    their own Kraken2 and BLAST legs (02k, 06k)
        verification_v3/units/kaiju_units.params.json
A Kaiju unit matches a Kraken2 unit (units.tsv) when sample, rank and taxid agree
after both taxids are resolved through the shared taxdump.
Usage : python3 01b_kaiju_units.py [ARCHIVE_ROOT] [--jobs 8]   (stdlib only)
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

p = argparse.ArgumentParser()
p.add_argument("root", nargs="?", default=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
p.add_argument("--jobs", type=int, default=8)
args = p.parse_args()
A = args.root
V = f"{A}/verification_v3"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()
MICROBIAL = {"2", "2157", "10239"}          # Bacteria, Archaea, Viruses
TX = vc.Taxonomy(TAXDIR)


def counts(s):
    """{(rank, taxid): reads} and the genus denominator for one sample."""
    per_call = Counter()
    with gzip.open(f"{V}/kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            per_call[line.rstrip("\n").split("\t")[1]] += 1
    c, unresolved, eukaryote = Counter(), 0, 0
    for tid, n in per_call.items():
        lin = TX.lineage(tid)
        if not lin:
            unresolved += n
            continue
        if MICROBIAL.isdisjoint(lin):
            eukaryote += n
            continue
        g = vc.ARCO_FAMILY if vc.ARCO_FAMILY in lin else TX.at_rank(tid, "genus")
        if not g:
            continue
        c[("genus", g)] += n
        # A species counts only when its reads also count for a genus: the
        # denominator is genus-resolved reads, so a genus-less "species" (NCBI
        # placeholders such as "Simkaniaceae bacterium", "Circular genetic element
        # sp.") would sit in the numerator only and exceed 100% (review 2026-10-05).
        sp = TX.at_rank(tid, "species")
        if sp:
            c[("species", sp)] += n
    total = sum(n for (rank, _), n in c.items() if rank == "genus")
    rows = []
    for (rank, tid), n in c.items():
        ra = n / total if total else 0.0
        if n >= vc.MIN_READS and ra >= vc.MIN_RA:
            name = "Arcobacteraceae" if tid == vc.ARCO_FAMILY else TX.name.get(tid, tid)
            rows.append((s, rank, tid, name, n, ra))
    return s, rows, total, unresolved, eukaryote


if __name__ == "__main__":
    samples = [x for x in open(f"{V}/units/samples.txt").read().split() if x]
    miss = [s for s in samples if not os.path.isfile(f"{V}/kaiju/{s}.kaiju.done")]
    if miss:
        sys.exit(f"REFUSING: {len(miss)} samples without a finished Kaiju leg: {miss[:5]}")
    with Pool(args.jobs) as pool:
        res = pool.map(counts, samples, chunksize=2)
    kraken = set()
    with open(f"{V}/units/units.tsv") as fh:
        next(fh)
        for line in fh:
            s, rank, tid = line.split("\t")[:3]
            kraken.add((s, rank, tid if tid == vc.ARCO_FAMILY else (TX.resolve(tid) or tid)))
    n, n_only = Counter(), Counter()
    head = "sample\trank\ttaxid\tname\treads\trel_abundance"
    with open(f"{V}/units/kaiju_units.tsv.tmp", "w") as out, open(f"{V}/units/kaiju_only_units.tsv.tmp", "w") as only:
        out.write(head + "\tkraken_unit\n")
        only.write(head + "\n")
        for s, rows, *_ in res:
            for r in sorted(rows, key=lambda r: (r[1], -r[4])):
                line = "\t".join(map(str, r[:5])) + f"\t{r[5]:.6g}"
                both = (r[0], r[1], r[2]) in kraken
                out.write(line + ("\tyes\n" if both else "\tno\n"))
                n[r[1]] += 1
                if not both:
                    only.write(line + "\n")
                    n_only[r[1]] += 1
    os.replace(f"{V}/units/kaiju_units.tsv.tmp", f"{V}/units/kaiju_units.tsv")
    os.replace(f"{V}/units/kaiju_only_units.tsv.tmp", f"{V}/units/kaiju_only_units.tsv")
    params = dict(rule=dict(min_reads=vc.MIN_READS, min_rel_abundance=vc.MIN_RA,
                            denominator="Kaiju genus-rank clade reads within Bacteria, Archaea and Viruses",
                            kept_domains=sorted(MICROBIAL), merged_family=vc.ARCO_FAMILY),
                  taxonomy=TAXDIR, samples=len(samples), units=dict(n), kaiju_only_units=dict(n_only),
                  reads_unresolved=sum(r[3] for r in res), reads_eukaryote=sum(r[4] for r in res))
    json.dump(params, open(f"{V}/units/kaiju_units.params.json", "w"), indent=2)
    print(json.dumps(params, indent=2))
