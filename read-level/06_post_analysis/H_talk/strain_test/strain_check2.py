#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# strain_check2.py
# Purpose: second check of strain_compare.py, with different code and more
#          genera.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python strain_test/strain_check2.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_check2.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""strain_check2.py - second check of strain_compare.py, with different code and more genera.

samtools consensus per pool (not mpileup), compared base by base as strings; new random split; a second Stenotrophomonas
reference; Acinetobacter, Psychrobacter and Pseudomonas added. Reads are mapped competitively to all references, so each
goes to its closest one. d = consensus differences per 1,000 sites called in both pools; pairs under MIN_SITES are dropped.
"""
import gzip
import random
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MIN_SITES = 2000
s = pd.read_csv(HERE / "samples.tsv", sep="\t").drop_duplicates("sample_code")
random.seed(20261102)
pools = defaultdict(list)
for cy, g in s.groupby("cy"):
    codes = sorted(g.sample_code)
    random.shuffle(codes)
    if len(codes) >= 2:
        pools[f"{cy}.a"] = codes[: len(codes) // 2]
        pools[f"{cy}.b"] = codes[len(codes) // 2:]
length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(HERE / "refs2.fa.fai")}
refs = list(length)
pre = sorted({r.split("|")[0] for r in refs})
seq = {}
for p, codes in sorted(pools.items()):
    bam = HERE / f"merged2/{p}.bam"
    subprocess.run(["samtools", "merge", "-f", "-o", str(bam)] + [str(HERE / f"bam2/{c}.bam") for c in codes], check=True)
    fa = HERE / f"merged2/{p}.fa"
    subprocess.run(["samtools", "consensus", "-f", "fasta", "-a", "--mode", "simple", "-d", "2", "-c", "0.9", "--min-MQ", "30", "--min-BQ", "20", "--no-use-qual", "--show-ins", "no", "--show-del", "yes", "-o", str(fa), str(bam)], check=True)
    cur = {}
    name = None
    for line in open(fa):
        if line[0] == ">":
            name = line[1:].split()[0]
            cur[name] = []
        else:
            cur[name].append(line.strip().upper())
    seq[p] = {k: "".join(v) for k, v in cur.items()}
    print(p, len(codes), flush=True)
rows = []
names = sorted(seq)
for g in pre:
    ctg = [r for r in refs if r.startswith(g + "|")]
    arr = {}
    for p in names:
        a = "".join(seq[p].get(c, "").ljust(length[c], "N") for c in ctg)
        arr[p] = np.frombuffer(a.encode(), dtype="S1")
    L = sum(length[c] for c in ctg)
    called = {k: np.isin(v, [b"A", b"C", b"G", b"T"]) for k, v in arr.items()}
    print(g, "length", L, "pools with data", sum(v.sum() > 0 for v in called.values()), flush=True)
    keys = sorted(arr)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            both = called[a] & called[b]
            n = int(both.sum())
            if n < MIN_SITES:
                continue
            rows.append({"ref": g, "c1": a.rsplit(".", 1)[0], "c2": b.rsplit(".", 1)[0], "sites": n, "diff": int((arr[a][both] != arr[b][both]).sum())})
d = pd.DataFrame(rows)
d.to_csv(HERE / "strain_distance2.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_rows", 300, "display.max_columns", 20)
for g, x in d.groupby("ref"):
    y = x.assign(a=x[["c1", "c2"]].min(axis=1), b=x[["c1", "c2"]].max(axis=1)).groupby(["a", "b"]).agg(sites=("sites", "sum"), diff=("diff", "sum")).reset_index()
    y["d"] = (1000 * y["diff"] / y.sites).round(2)
    print("\n", g)
    print(y.pivot(index="a", columns="b", values="d").to_string())
    print("kb compared")
    print((y.pivot(index="a", columns="b", values="sites") / 1000).round(0).fillna(0).astype(int).to_string())
