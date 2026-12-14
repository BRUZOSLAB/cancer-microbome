#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01_units.py
# Purpose: Build the (sample, taxon) units to confirm: every genus and species
#          Kraken 2 detects under the atlas rule, all 563 samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/01_units.py
# ------------------------------------------------------------------------------
"""01_units.py — the (sample, taxon) units that need triple confirmation.

A unit is every genus and every species that Kraken2 detects in a sample under
the atlas rule (v3common.detections = make_atlas.py: >= 10 reads and >= 1% of
the sample's genus-resolved reads, Homo excluded, Arcobacteraceae genera merged
into the family entry 2808963). All 563 samples (the refine.stats.tsv list), not
only the 462 healthy ones the atlas shows.

Input : results/04_refined/*.refine.stats.tsv   (sample list)
        results/05_kraken2/<sample>.kraken2.report
Output: verification_v3/units/samples.txt          (sorted sample list, 1 per line)
        verification_v3/units/units.tsv            (sample rank taxid name reads rel_abundance)
        verification_v3/units/units.params.json    (rule + counts, for the record)
Usage : python3 01_units.py [ARCHIVE_ROOT]
        (default root /mnt/slurm-406/ahakimzadeh/Alicia_nature_data; stdlib only)
"""
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

A = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v3/units"
os.makedirs(V, exist_ok=True)

samples = sorted(os.path.basename(f)[:-len(".refine.stats.tsv")]
                 for f in glob.glob(f"{A}/results/04_refined/*.refine.stats.tsv"))
missing = [s for s in samples if not os.path.isfile(f"{A}/results/05_kraken2/{s}.kraken2.report")]
if missing:
    sys.exit(f"REFUSING: {len(missing)} samples without a Kraken2 report: {missing[:5]}")

n_units = {"genus": 0, "species": 0}
zero = []
with open(f"{V}/units.tsv.tmp", "w") as out:
    out.write("sample\trank\ttaxid\tname\treads\trel_abundance\n")
    for s in samples:
        rows, total = vc.detections(f"{A}/results/05_kraken2/{s}.kraken2.report")
        k = 0
        for rank, tid, name, n, ra, det in rows:
            if det:
                out.write(f"{s}\t{rank}\t{tid}\t{name}\t{n}\t{ra:.6g}\n")
                n_units[rank] += 1
                k += 1
        if k == 0:
            zero.append(s)
os.replace(f"{V}/units.tsv.tmp", f"{V}/units.tsv")
with open(f"{V}/samples.txt", "w") as fh:
    fh.write("\n".join(samples) + "\n")
params = dict(rule=dict(min_reads=vc.MIN_READS, min_rel_abundance=vc.MIN_RA,
                        denominator="sum of genus-rank clade reads (Arcobacteraceae family clade replaces its genera)",
                        excluded=sorted(vc.HOST_ARTEFACT), merged_family=vc.ARCO_FAMILY),
              samples=len(samples), units=n_units, samples_without_units=zero)
with open(f"{V}/units.params.json", "w") as fh:
    json.dump(params, fh, indent=2)
print(json.dumps(params, indent=2))
