#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04_blast_prep.py
# Purpose: One BLAST query set for the cohort in fixed-size chunks; refuses to
#          run until the Kraken 2 leg is complete.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/04_blast_prep.py
# ------------------------------------------------------------------------------
"""04_blast_prep.py — one BLAST query set for the whole cohort, in fixed-size chunks.

Runs on slurm-406 after the Kraken2 leg is complete for ALL samples (it refuses
otherwise). Standard library only.

  1. Gate: every sample of units/samples.txt has kraken/<S>.kraken.done and a
     report_check of 'match'; every unit of units.tsv has its draw in
     <S>.blastq.map.tsv (n = min(20, clade reads), from <S>.k2check.tsv).
  2. Distinct (sample, read_id) pairs -> query ids Q00000001.. (a read drawn for
     both a genus and a species unit is BLASTed once).
  3. Queries are shuffled with a fixed seed across samples, then cut into chunks
     of CHUNK reads, so every chunk has the same mix of taxa (load balance: one
     Vibrio-rich sample does not make one slow chunk).
  4. Idempotent: if blast/queries.tsv exists, the new query set must be identical
     (same md5) or the script refuses; chunks are never renumbered once made.

Usage : python3 04_blast_prep.py [ARCHIVE_ROOT] [CHUNK=2500]
Output: verification_v3/blast/queries.tsv          qid sample read_id chunk
        verification_v3/blast/chunks/chunk_NNNN.fa  (headers: >Qxxxxxxxx)
        verification_v3/blast/chunks.txt            one chunk name per line (array index = line)
        verification_v3/blast/prep.json             counts, chunk size, md5 of queries.tsv
"""
import hashlib
import json
import os
import random
import sys

A = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
CHUNK = int(sys.argv[2]) if len(sys.argv) > 2 else 2500
V = f"{A}/verification_v3"
K, B = f"{V}/kraken", f"{V}/blast"

samples = [s for s in open(f"{V}/units/samples.txt").read().split() if s]
units = {}
with open(f"{V}/units/units.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        units.setdefault(f[0], set()).add((f[1], f[2]))

problems = []
for s in samples:
    if not os.path.isfile(f"{K}/{s}.kraken.done"):
        problems.append(f"{s}: no kraken.done")
        continue
    if open(f"{K}/{s}.report_check").read().strip() != "match":
        problems.append(f"{s}: report mismatch")
        continue
    want = {}
    with open(f"{K}/{s}.k2check.tsv") as fh:
        next(fh)
        for line in fh:
            rank, tid, n_rep, n_pr, n_dr = line.rstrip("\n").split("\t")
            want[(rank, tid)] = int(n_dr)
            if int(n_dr) != min(20, int(n_rep)):
                problems.append(f"{s} {rank}:{tid}: drew {n_dr} of {n_rep}")
    if set(want) != units.get(s, set()):
        problems.append(f"{s}: k2check units differ from units.tsv")
    got = {}
    with open(f"{K}/{s}.blastq.map.tsv") as fh:
        next(fh)
        for line in fh:
            _, rank, tid, _ = line.split("\t")
            got[(rank, tid)] = got.get((rank, tid), 0) + 1
    if any(got.get(u, 0) != n for u, n in want.items()):
        problems.append(f"{s}: blastq.map.tsv does not hold every draw")
if problems:
    sys.exit(f"REFUSING: Kraken2 leg incomplete ({len(problems)} problems):\n  " + "\n  ".join(problems[:30]))

# distinct reads, sequences from the per-sample mate-1 FASTA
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
random.Random("v3-blast-chunks").shuffle(reads)

rows = []
for i, (s, r, _) in enumerate(reads):
    rows.append(f"Q{i + 1:08d}\t{s}\t{r}\tchunk_{i // CHUNK + 1:04d}\n")
body = "qid\tsample\tread_id\tchunk\n" + "".join(rows)
md5 = hashlib.md5(body.encode()).hexdigest()
os.makedirs(f"{B}/chunks", exist_ok=True)
if os.path.isfile(f"{B}/queries.tsv"):
    old = hashlib.md5(open(f"{B}/queries.tsv", "rb").read()).hexdigest()
    if old != md5:
        sys.exit("REFUSING: blast/queries.tsv exists and differs from the query set built now. "
                 "Chunks must not be renumbered under finished BLAST results; investigate.")
    print("query set unchanged; chunks kept")
    sys.exit(0)

n_chunks = (len(reads) + CHUNK - 1) // CHUNK
for c in range(n_chunks):
    name = f"chunk_{c + 1:04d}"
    with open(f"{B}/chunks/{name}.fa.tmp", "w") as fh:
        for i in range(c * CHUNK, min(len(reads), (c + 1) * CHUNK)):
            fh.write(f">Q{i + 1:08d}\n{reads[i][2]}\n")
    os.replace(f"{B}/chunks/{name}.fa.tmp", f"{B}/chunks/{name}.fa")
with open(f"{B}/chunks.txt", "w") as fh:
    fh.write("".join(f"chunk_{c + 1:04d}\n" for c in range(n_chunks)))
with open(f"{B}/queries.tsv.tmp", "w") as fh:
    fh.write(body)
os.replace(f"{B}/queries.tsv.tmp", f"{B}/queries.tsv")
info = dict(samples=len(samples), queries=len(reads), chunk_size=CHUNK, chunks=n_chunks, queries_md5=md5)
json.dump(info, open(f"{B}/prep.json", "w"), indent=2)
print(json.dumps(info, indent=2))
