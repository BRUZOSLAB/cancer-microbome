#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_gate_checks.py
# Purpose: robustness of the gate's central estimate (UMF_genus).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/02_gate_checks.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/02_gate_checks.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""02_gate_checks.py - robustness of the gate's central estimate (UMF_genus).

1. Which call categories and genera carry the 'credible' Kaiju reads on Kraken2-
   unclassified pairs (all 563 samples).
2. Held-out host-noise floor. The 184 host-noise genera were chosen with the same
   2.2 M escaped cockle reads that give the floor, so the in-sample 'credible' floor
   (47 reads) is optimistic by construction. Here the escaped set is split in two
   halves by read id (hash parity); the host-noise rule of
   verification_v3/scripts/09_kaiju_host_noise.py is re-derived on half A only,
   and the share of half-B reads that land in genera half A calls credible is the
   held-out floor. Repeated with A/B swapped.
"""
import gzip
import hashlib
import os
from collections import Counter, defaultdict

import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
V = f"{ROOT}/verification_v3"
OUT = f"{ROOT}/analysis_20261016/E_gtdb/gate"
ARCO = "2808963"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()
parent, rank, name = {}, {}, {}
with open(f"{TAXDIR}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        parent[f[0]], rank[f[0]] = f[1], f[2]
with open(f"{TAXDIR}/names.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        if f[3].startswith("scientific name"):
            name[f[0]] = f[1]
merged = {}
with open(f"{TAXDIR}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[f[0]] = f[1].split("\t")[0]
_c = {}


def ba_genus(t):
    if t in _c:
        return _c[t]
    x, lin = merged.get(t, t), []
    while x in parent:
        lin.append(x)
        if parent[x] == x:
            break
        x = parent[x]
    s = set(lin)
    g = None
    if "2" in s or "2157" in s:
        g = ARCO if ARCO in s else next((y for y in lin if rank.get(y) == "genus"), "nogenus")
    _c[t] = g
    return g


hn = pd.read_csv(f"{V}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
call = dict(zip(hn.taxid, hn.kaiju_host_noise_call))

# 1. composition of the credible reads
extra = defaultdict(Counter)       # genus -> sample -> reads
with open(f"{V}/units/kaiju_extra_counts.tsv") as fh:
    next(fh)
    for line in fh:
        s, t, n = line.rstrip("\n").split("\t")
        g = ba_genus(t)
        if g and g != "nogenus":
            extra[g][s] += int(n)
cat = Counter()
for g, per in extra.items():
    cat[call.get(g, "below_10_reads_everywhere")] += sum(per.values())
pd.Series(cat).rename("reads").to_csv(f"{OUT}/credible_reads_by_call.tsv", sep="\t")
top = sorted(((sum(p.values()), len(p), g) for g, p in extra.items()
              if call.get(g) != "compatible_with_host_noise"), reverse=True)[:40]
pd.DataFrame([(name.get(g, "Arcobacteraceae" if g == ARCO else g), g, n, ns, call.get(g, ""))
              for n, ns, g in top],
             columns=["genus", "taxid", "kaiju_extra_reads_all563", "n_samples", "host_noise_call"]
             ).to_csv(f"{OUT}/top_credible_genera.tsv", sep="\t", index=False)

# 2. held-out floor
refined = {}
for s in open(f"{V}/units/samples.txt").read().split():
    with open(f"{ROOT}/results/04_refined/{s}.refine.stats.tsv") as fh:
        refined[s] = int(fh.read().split("\n")[1].split("\t")[3])
halves = [Counter(), Counter()]
nh = [0, 0]
# denominators: every escaped pair, including those Kaiju left unclassified, split by parity.
# Only classified pairs are in the file; total pairs 2.2 M are split 50/50 in expectation.
with gzip.open(f"{V}/noise_kaiju/escaped.kaiju.C.tsv.gz", "rt") as fh:
    for line in fh:
        rid, t = line.rstrip("\n").split("\t")
        h = hashlib.md5(rid.encode()).digest()[0] & 1
        g = ba_genus(t)
        if g:
            halves[h][g] += 1
            nh[h] += 1
sim = Counter()
with gzip.open(f"{V}/noise_kaiju/sim.kaiju.C.tsv.gz", "rt") as fh:
    for line in fh:
        g = ba_genus(line.rstrip("\n").split("\t")[1])
        if g:
            sim[g] += 1
half_pairs = 1_100_000
rows = []
for a in (0, 1):
    b = 1 - a
    A, B = halves[a], halves[b]
    noisy = set()
    for g, per in extra.items():
        if g == "nogenus":
            continue
        rate = max(A[g], 3) / half_pairs
        ratios = [n / (rate * refined[s]) for s, n in per.items() if n >= 10]
        if not ratios:
            continue
        share = sum(r > 10 for r in ratios) / len(ratios)
        if A[g] + sim[g] > 0 and share < 0.5:
            noisy.add(g)
    b_ba = sum(B.values())
    b_cred = sum(n for g, n in B.items() if g != "nogenus" and g not in noisy)
    rows.append(dict(train_half=a, n_noise_genera=len(noisy), test_BA_calls=b_ba,
                     test_credible_calls=b_cred, heldout_credible_floor=b_cred / half_pairs,
                     heldout_BA_floor=b_ba / half_pairs))
fl = pd.DataFrame(rows)
fl.to_csv(f"{OUT}/heldout_credible_floor.tsv", sep="\t", index=False)
print(fl.to_string())
print(pd.Series(cat))
print(pd.read_csv(f"{OUT}/top_credible_genera.tsv", sep="\t").head(25).to_string())
