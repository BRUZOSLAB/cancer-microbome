#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# strain_compare.py
# Purpose: is the same strain present across countries? Works at low coverage.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python strain_test/strain_compare.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_compare.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""strain_compare.py - is the same strain present across countries? Works at low coverage.

Samples of one country-year are split at random into halves a and b, so each country gives its own baseline. All refined
reads were mapped directly (no Kraken selection), primary alignments, MAPQ >= 30, at most 3% mismatches per aligned base.
  d(A,B)   at sites with >= 2 reads and one base at >= 90% in both pools: consensus differences per 1,000 compared sites
  share    at sites where pool A differs from the reference (>= 2 reads, >= 90%): share of pool B's reads with A's base
Same population: d between countries is about d inside one country. Different strains: d between is clearly larger. Sites
with fewer than MIN_SITES compared are not reported.
"""
import json
import random
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MIN_SITES, MIN_DEPTH, MIN_FREQ = 2000, 2, 0.9
PREFIX = {"Leclercia": "lecl", "Stenotrophomonas": "steno", "Renibacterium": "reni"}
BASES = "ACGT"
INDEL = re.compile(r"[+-](\d+)")


def base_counts(s):
    """A, C, G, T counts in one mpileup base string (reference matches are given as '.' and ',')."""
    out, i, n = {"ref": 0, "A": 0, "C": 0, "G": 0, "T": 0}, 0, len(s)
    while i < n:
        c = s[i]
        if c == "^":
            i += 2
            continue
        if c in "+-":
            m = INDEL.match(s, i)
            i = m.end() + int(m.group(1))
            continue
        if c in ".,":
            out["ref"] += 1
        elif c.upper() in BASES:
            out[c.upper()] += 1
        i += 1
    return out


def consensus(v):
    """index of the consensus base or -1."""
    t = v.sum()
    if t < MIN_DEPTH:
        return -1
    j = int(v.argmax())
    return j if v[j] >= MIN_FREQ * t else -1


s = pd.read_csv(HERE / "samples.tsv", sep="\t")
refs = {}
for line in open(HERE / "refs.fa.fai"):
    n = line.split("\t")
    refs[n[0]] = int(n[1])
all_rows, shares = [], []
for genus, pre in PREFIX.items():
    x = s[s.genus == genus]
    random.seed(20261101)
    pools = defaultdict(list)
    for cy, g in x.groupby("cy"):
        codes = sorted(g.sample_code)
        if len(codes) < 2:
            continue
        random.shuffle(codes)
        pools[f"{cy}.a"] = codes[: len(codes) // 2]
        pools[f"{cy}.b"] = codes[len(codes) // 2:]
    bed = HERE / f"{pre}.bed"
    bed.write_text("".join(f"{k}\t0\t{v}\n" for k, v in refs.items() if k.startswith(pre + "|")))
    names, bams = [], []
    for p, codes in sorted(pools.items()):
        out = HERE / f"merged/{pre}.{p}.bam"
        subprocess.run(["samtools", "merge", "-f", "-L", str(bed), "-o", str(out)] + [str(HERE / f"bam/{c}.bam") for c in codes], check=True)
        subprocess.run(["samtools", "index", str(out)], check=True)
        names.append(p)
        bams.append(str(out))
    print(genus, "pools", len(names), {n: len(pools[n]) for n in names}, flush=True)
    cmd = ["samtools", "mpileup", "-f", str(HERE / "refs.fa"), "-l", str(bed), "-q", "30", "-Q", "20", "-B", "-a", "--no-output-ins", "--no-output-del", "--no-output-ends"] + bams
    cmd = [c for c in cmd if c != "-a"]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    G = len(names)
    con = []   # per site: consensus index per pool, depth vectors kept for share
    cnt = []
    refbase = []
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        r = f[2].upper()
        if r not in BASES:
            continue
        v = np.zeros((G, 4), dtype=np.int32)
        cover = 0
        for k in range(G):
            d = int(f[3 + 3 * k])
            if d == 0:
                continue
            b = base_counts(f[4 + 3 * k])
            v[k] = [b["A"], b["C"], b["G"], b["T"]]
            v[k, BASES.index(r)] += b["ref"]
            cover += v[k].sum() > 0
        if cover >= 2:
            cnt.append(v)
            refbase.append(BASES.index(r))
    p.wait()
    C = np.stack(cnt)
    R = np.array(refbase)
    print(genus, "sites covered in >= 2 pools", len(R), flush=True)
    T = C.sum(2)
    J = C.argmax(2)
    TOP = np.take_along_axis(C, J[..., None], 2)[..., 0]
    CON = np.where((T >= MIN_DEPTH) & (TOP >= MIN_FREQ * T), J, -1)
    for i in range(G):
        for j in range(i + 1, G):
            both = (CON[:, i] >= 0) & (CON[:, j] >= 0)
            n = int(both.sum())
            if n < MIN_SITES:
                continue
            diff = int((CON[both, i] != CON[both, j]).sum())
            ci, cj = names[i].rsplit(".", 1)[0], names[j].rsplit(".", 1)[0]
            all_rows.append({"genus": genus, "pool_1": names[i], "pool_2": names[j], "type": "same country-year" if ci == cj else "different country-year", "sites": n, "diff": diff, "d_per_kb": 1000 * diff / n})
    for i in range(G):
        alt = (CON[:, i] >= 0) & (CON[:, i] != R)
        for j in range(G):
            if i == j:
                continue
            rows = np.flatnonzero(alt & (T[:, j] > 0))
            n = int(T[rows, j].sum())
            if n < 200:
                continue
            k = int(C[rows, j, CON[rows, i]].sum())
            ci, cj = names[i].rsplit(".", 1)[0], names[j].rsplit(".", 1)[0]
            shares.append({"genus": genus, "from": names[i], "to": names[j], "type": "same country-year" if ci == cj else "different country-year", "reads": n, "share": k / n})
d = pd.DataFrame(all_rows)
d.to_csv(HERE / "strain_distance.tsv", sep="\t", index=False)
sh = pd.DataFrame(shares)
sh.to_csv(HERE / "strain_share.tsv", sep="\t", index=False)
pd.set_option("display.width", 200, "display.max_rows", 300)
if len(d):
    print(d.groupby(["genus", "type"]).agg(pairs=("d_per_kb", "size"), median_d=("d_per_kb", "median"), min_d=("d_per_kb", "min"), max_d=("d_per_kb", "max"), median_sites=("sites", "median")).round(3).to_string())
    print(d.sort_values(["genus", "type", "d_per_kb"]).round(3).to_string(index=False))
if len(sh):
    print(sh.groupby(["genus", "type"]).agg(pairs=("share", "size"), median=("share", "median"), lo=("share", "min"), hi=("share", "max")).round(3).to_string())
