#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_species.py
# Purpose: J_skin_species step 2. Reads kept: MAPQ >= 10 (in 01), aligned >= 80
#          bp, identity >= 0.90. Per sample: reads per genome, median identity,
#          share of the genus. Pooled over samples: reads, median identity, and
#          breadth of coverage against the breadth expected if the same reads
#          were spread evenly (1 - exp(-depth)). A ratio near 1 means reads
#          cover the whole genome (a real genome); far below 1 means they pile
#          on a few conserved regions.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/J_skin_species" && python scripts/02_species.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/J_skin_species/scripts/02_species.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""J_skin_species step 2. Reads kept: MAPQ >= 10 (in 01), aligned >= 80 bp, identity >= 0.90.
Per sample: reads per genome, median identity, share of the genus. Pooled over samples: reads, median identity,
and breadth of coverage against the breadth expected if the same reads were spread evenly (1 - exp(-depth)).
A ratio near 1 means reads cover the whole genome (a real genome); far below 1 means they pile on a few conserved regions."""
import collections, math, re, subprocess, sys
import numpy as np, pandas as pd
W = sys.argv[1]
G = pd.read_csv(f"{W}/ref/genomes.tsv", sep="\t").set_index("acc")
S = pd.read_csv(f"{W}/ref/samples.tsv", sep="\t")
glen = collections.Counter()
for l in open(f"{W}/ref/panel.fa.fai"):
    f = l.split("\t"); glen[f[0].split("|")[0]] += int(f[1])
cig = re.compile(r"(\d+)([MIDNSHP=X])")
rows = []; pooled = collections.defaultdict(list); bases = collections.Counter()
for s in S.sample_code:
    c = collections.defaultdict(list)
    for line in subprocess.run(["samtools", "view", f"{W}/out/{s}.bam"], capture_output=True, text=True).stdout.splitlines():
        f = line.split("\t", 12); m = i = d = 0
        for n, op in cig.findall(f[5]):
            n = int(n); m += n if op in "M=X" else 0; i += n if op == "I" else 0; d += n if op == "D" else 0
        nm = re.search(r"\tNM:i:(\d+)", line)
        if m + i < 80 or not nm: continue
        ident = 1 - int(nm.group(1)) / (m + i + d)
        if ident < 0.90: continue
        g = f[2].split("|")[0]; c[g].append(ident); pooled[g].append(ident); bases[g] += m
    for g, v in c.items():
        rows.append((s, g, len(v), float(np.median(v)), float(np.mean(np.array(v) >= 0.99))))
H = pd.DataFrame(rows, columns=["sample_code", "genome", "reads", "median_identity", "frac_ge_0.99"]).join(G[["genus", "species"]], on="genome")
H["genus0"] = H.genus.str.replace(r"_[A-Z]+$", "", regex=True)
H["share_of_genus"] = H.reads / H.groupby(["sample_code", "genus0"]).reads.transform("sum")
H = H.merge(S, on="sample_code"); H.to_csv(f"{W}/results/per_sample_species.tsv", sep="\t", index=False)
# pooled breadth
subprocess.run(["samtools", "merge", "-f", "-@", "8", f"{W}/out/pooled.bam"] + [f"{W}/out/{s}.bam" for s in S.sample_code], check=True)
subprocess.run(["samtools", "index", f"{W}/out/pooled.bam"], check=True)
cov = collections.Counter()
for l in subprocess.run(["samtools", "coverage", "-H", f"{W}/out/pooled.bam"], capture_output=True, text=True).stdout.splitlines():
    f = l.split("\t"); cov[f[0].split("|")[0]] += int(f[4])
P = []
for g, v in pooled.items():
    depth = bases[g] / glen[g]; exp = 1 - math.exp(-depth)
    P.append(dict(genome=g, genus=G.at[g, "genus"], species=G.at[g, "species"], reads=len(v), median_identity=float(np.median(v)),
                  frac_ge_0_99=float(np.mean(np.array(v) >= 0.99)), samples=int((H.genome == g).sum()),
                  breadth=cov[g] / glen[g], breadth_expected=exp, breadth_ratio=(cov[g] / glen[g]) / exp if exp else np.nan))
P = pd.DataFrame(P).sort_values("reads", ascending=False); P.to_csv(f"{W}/results/pooled_species.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print(P.head(25).round(4).to_string())
top = H.sort_values("reads", ascending=False).groupby(["sample_code", "genus0"]).head(2)
top = top[top.genus0.isin(["Cutibacterium", "Staphylococcus"])]
print(top[["sample_code", "country_name", "genus0", "species", "reads", "share_of_genus", "median_identity", "frac_ge_0.99"]].sort_values(["genus0", "sample_code", "reads"], ascending=[True, True, False]).round(3).to_string())
print("DONE")
