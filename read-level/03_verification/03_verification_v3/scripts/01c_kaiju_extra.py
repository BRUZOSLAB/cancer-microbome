#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01c_kaiju_extra.py
# Purpose: Read-level merge: count Kaiju's calls on the read pairs Kraken 2
#          left unclassified.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/01c_kaiju_extra.py
# ------------------------------------------------------------------------------
"""01c_kaiju_extra.py — the reads Kaiju adds: classified by Kaiju, unclassified by Kraken2.

Read-level merge for the atlas (user decision 2026-10-05): every read keeps
Kraken2's call; a read Kraken2 left unclassified takes Kaiju's call. Kraken2's
side is the results/05_kraken2 report itself (clade counts, unchanged). This script
counts the other side: per sample, Kaiju's calls on the pairs Kraken2 did not
classify, by Kaiju taxid. make_atlas.py turns them into genus and species clade
counts (Bacteria, Archaea and Viruses only) and adds them to Kraken2's.

Gate: the full Kraken2 per-read calls (kaiju_draw/<S>.k2calls.tsv.gz, from the
rerun whose report was byte-identical to results/05_kraken2) must hold exactly the
report's classified count (root clade), or the sample is refused.

Output: verification_v3/units/kaiju_extra_counts.tsv   sample taxid reads
        verification_v3/units/kaiju_extra_samples.tsv  sample kraken_classified kaiju_classified kaiju_extra
        verification_v3/units/kaiju_extra.params.json
Usage : python3 01c_kaiju_extra.py [ARCHIVE_ROOT] [--jobs 6]   (stdlib only)
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
from collections import Counter
from multiprocessing import Pool

p = argparse.ArgumentParser()
p.add_argument("root", nargs="?", default=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
p.add_argument("--jobs", type=int, default=6)
args = p.parse_args()
A = args.root
V = f"{A}/verification_v3"


def one(s):
    classified = None
    with open(f"{A}/results/05_kraken2/{s}.kraken2.report") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[4] == "1":
                classified = int(f[1])
                break
    k2 = set()
    with gzip.open(f"{V}/kaiju_draw/{s}.k2calls.tsv.gz", "rt") as fh:
        for line in fh:
            k2.add(line.split("\t", 1)[0])
    if len(k2) != (classified or 0):
        return s, None, f"{s}: {len(k2)} Kraken2 per-read calls, report says {classified} classified"
    extra, n_kaiju = Counter(), 0
    with gzip.open(f"{V}/kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            rid, tid = line.rstrip("\n").split("\t")
            n_kaiju += 1
            if rid not in k2:
                extra[tid] += 1
    return s, (len(k2), n_kaiju, extra), None


if __name__ == "__main__":
    samples = [x for x in open(f"{V}/units/samples.txt").read().split() if x]
    miss = [s for s in samples if not os.path.isfile(f"{V}/kaiju_draw/{s}.k2calls.tsv.gz")
            or open(f"{V}/kaiju_draw/{s}.report_check").read().strip() != "match"]
    if miss:
        sys.exit(f"REFUSING: {len(miss)} samples without verified Kraken2 per-read calls: {miss[:5]}")
    with Pool(args.jobs) as pool:
        res = pool.map(one, samples, chunksize=2)
    bad = [e for _, _, e in res if e]
    if bad:
        sys.exit("REFUSING:\n  " + "\n  ".join(bad[:20]))
    with open(f"{V}/units/kaiju_extra_counts.tsv.tmp", "w") as out, \
            open(f"{V}/units/kaiju_extra_samples.tsv.tmp", "w") as summ:
        out.write("sample\ttaxid\treads\n")
        summ.write("sample\tkraken_classified\tkaiju_classified\tkaiju_extra\n")
        for s, (n_k2, n_kj, extra), _ in res:
            for tid, n in sorted(extra.items(), key=lambda kv: -kv[1]):
                out.write(f"{s}\t{tid}\t{n}\n")
            summ.write(f"{s}\t{n_k2}\t{n_kj}\t{sum(extra.values())}\n")
    for f in ("kaiju_extra_counts.tsv", "kaiju_extra_samples.tsv"):
        os.replace(f"{V}/units/{f}.tmp", f"{V}/units/{f}")
    params = dict(rule="read keeps Kraken2's call; a pair Kraken2 left unclassified takes Kaiju's call",
                  samples=len(samples),
                  kaiju_extra_reads=sum(sum(r[1][2].values()) for r in res),
                  outputs_md5={f: hashlib.md5(open(f"{V}/units/{f}", "rb").read()).hexdigest()
                               for f in ("kaiju_extra_counts.tsv", "kaiju_extra_samples.tsv")})
    json.dump(params, open(f"{V}/units/kaiju_extra.params.json", "w"), indent=2)
    print(json.dumps(params, indent=2))
