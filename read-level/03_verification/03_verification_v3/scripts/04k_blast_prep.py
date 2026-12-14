#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04k_blast_prep.py
# Purpose: BLAST query set for the Kaiju-only units.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/04k_blast_prep.py
# ------------------------------------------------------------------------------
"""04k_blast_prep.py — BLAST query set for the Kaiju-only units, in its own folder.

Same design as 04_blast_prep.py (distinct reads, shuffled with a fixed seed, fixed
chunks, idempotent), over the draws of 02k_kaiju_draw.sbatch, into blast_kaiju/ so
the finished first round in blast/ is never touched.

  Gate: every sample of units/kaiju_only_samples.txt has kaiju_draw/<S>.kdraw.done,
  a report_check of 'match', every unit drawn min(20, unit reads) times.

Usage : python3 04k_blast_prep.py [ARCHIVE_ROOT] [CHUNK=2500]
Output: verification_v3/blast_kaiju/{queries.tsv,chunks/chunk_NNNN.fa,chunks.txt,prep.json}
"""
import hashlib
import json
import os
import random
import sys

A = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
CHUNK = int(sys.argv[2]) if len(sys.argv) > 2 else 2500
V = f"{A}/verification_v3"
K, B = f"{V}/kaiju_draw", f"{V}/blast_kaiju"

samples = [s for s in open(f"{V}/units/kaiju_only_samples.txt").read().split() if s]
units = {}
with open(f"{V}/units/kaiju_only_units.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        units.setdefault(f[0], {})[(f[1], f[2])] = int(f[4])

problems = []
for s in samples:
    if not os.path.isfile(f"{K}/{s}.kdraw.done"):
        problems.append(f"{s}: no kdraw.done")
        continue
    if open(f"{K}/{s}.report_check").read().strip() != "match":
        problems.append(f"{s}: report mismatch")
        continue
    got = {}
    with open(f"{K}/{s}.blastq.map.tsv") as fh:
        next(fh)
        for line in fh:
            _, rank, tid, _ = line.split("\t")
            got[(rank, tid)] = got.get((rank, tid), 0) + 1
    for u, n in units.get(s, {}).items():
        if got.get(u, 0) != min(20, n):
            problems.append(f"{s} {u}: drew {got.get(u, 0)} of {n}")
if problems:
    sys.exit(f"REFUSING: Kaiju draw incomplete ({len(problems)} problems):\n  " + "\n  ".join(problems[:30]))

reads = []
for s in samples:
    seq, name = {}, None
    with open(f"{K}/{s}.blastq.fa") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seq[name] = []
            else:
                seq[name].append(line.strip())
    ids = sorted({line.split("\t")[3].rstrip("\n") for line in list(open(f"{K}/{s}.blastq.map.tsv"))[1:]})
    miss = [r for r in ids if r not in seq]
    if miss:
        sys.exit(f"REFUSING: {s}: {len(miss)} drawn reads missing from blastq.fa")
    reads += [(s, r, "".join(seq[r])) for r in ids]
reads.sort(key=lambda x: (x[0], x[1]))
random.Random("v3k-blast-chunks").shuffle(reads)

body = "qid\tsample\tread_id\tchunk\n" + "".join(
    f"K{i + 1:08d}\t{s}\t{r}\tchunk_{i // CHUNK + 1:04d}\n" for i, (s, r, _) in enumerate(reads))
md5 = hashlib.md5(body.encode()).hexdigest()
os.makedirs(f"{B}/chunks", exist_ok=True)
if os.path.isfile(f"{B}/queries.tsv"):
    if hashlib.md5(open(f"{B}/queries.tsv", "rb").read()).hexdigest() != md5:
        sys.exit("REFUSING: blast_kaiju/queries.tsv exists and differs from the query set built now.")
    print("query set unchanged; chunks kept")
    sys.exit(0)
n_chunks = (len(reads) + CHUNK - 1) // CHUNK
for c in range(n_chunks):
    name = f"chunk_{c + 1:04d}"
    with open(f"{B}/chunks/{name}.fa.tmp", "w") as fh:
        for i in range(c * CHUNK, min(len(reads), (c + 1) * CHUNK)):
            fh.write(f">K{i + 1:08d}\n{reads[i][2]}\n")
    os.replace(f"{B}/chunks/{name}.fa.tmp", f"{B}/chunks/{name}.fa")
with open(f"{B}/chunks.txt", "w") as fh:
    fh.write("".join(f"chunk_{c + 1:04d}\n" for c in range(n_chunks)))
with open(f"{B}/queries.tsv.tmp", "w") as fh:
    fh.write(body)
os.replace(f"{B}/queries.tsv.tmp", f"{B}/queries.tsv")
info = dict(samples=len(samples), queries=len(reads), chunk_size=CHUNK, chunks=n_chunks, queries_md5=md5)
json.dump(info, open(f"{B}/prep.json", "w"), indent=2)
print(json.dumps(info, indent=2))
