#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_verdicts.py
# Purpose: Per-sample verdicts, thresholds fixed before the run (2026-11-05),
#          the same as the 25-sample test: reads kept: MAPQ >= 10 (in the
#          sbatch), aligned >= 80 bp, identity >= 90%. A sample is CONFIRMED
#          for species X of a genus when all hold: (a) >= 10 reads of the genus
#          map; (b) X has the most reads of that genus among all 111 genomes;
#          (c) median identity of X's reads >= 99%; (d) breadth ratio of X >=
#          0.75 (bases covered / bases expected if X's reads were spread
#          evenly, 1 - exp(-depth)).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/J_skin_species" && python scripts/03_verdicts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/J_skin_species/scripts/03_verdicts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Per-sample verdicts, thresholds fixed before the run (2026-11-05), the same as the 25-sample test:
reads kept: MAPQ >= 10 (in the sbatch), aligned >= 80 bp, identity >= 90%.
A sample is CONFIRMED for species X of a genus when all hold:
  (a) >= 10 reads of the genus map;  (b) X has the most reads of that genus among all 111 genomes;
  (c) median identity of X's reads >= 99%;  (d) breadth ratio of X >= 0.75
      (bases covered / bases expected if X's reads were spread evenly, 1 - exp(-depth)).
Otherwise: 'too few reads' (fails a), or 'not confirmed' with the failing test named."""
import collections, math, re, subprocess, sys
import numpy as np, pandas as pd
W = sys.argv[1]
G = pd.read_csv(f"{W}/ref/genomes.tsv", sep="\t").set_index("acc")
G["genus0"] = G.genus.str.replace(r"_[A-Z]+$", "", regex=True)
S = pd.read_csv(f"{W}/ref/samples.tsv", sep="\t").set_index("sample_code")
glen = collections.Counter()
for l in open(f"{W}/ref/panel.fa.fai"):
    f = l.split("\t"); glen[f[0].split("|")[0]] += int(f[1])
cig = re.compile(r"(\d+)([MIDNSHP=X])")
rows, verd = [], []
for s in S.index:
    ids = collections.defaultdict(list); aligned = collections.Counter(); cov = collections.Counter()
    for line in subprocess.run(["samtools", "view", f"{W}/out/{s}.bam"], capture_output=True, text=True).stdout.splitlines():
        f = line.split("\t", 12); m = i = d = 0
        for n, op in cig.findall(f[5]):
            n = int(n); m += n if op in "M=X" else 0; i += n if op == "I" else 0; d += n if op == "D" else 0
        nm = re.search(r"\tNM:i:(\d+)", line)
        if m + i < 80 or not nm: continue
        ident = 1 - int(nm.group(1)) / (m + i + d)
        if ident < 0.90: continue
        g = f[2].split("|")[0]; ids[g].append(ident); aligned[g] += m
    for l in open(f"{W}/out/{s}.cov"):
        f = l.split("\t"); cov[f[0].split("|")[0]] += int(f[4])
    for g, v in ids.items():
        depth = aligned[g] / glen[g]; exp = 1 - math.exp(-depth)
        rows.append(dict(sample_code=s, genome=g, genus=G.at[g, "genus0"], species=G.at[g, "species"], reads=len(v),
                         median_identity=float(np.median(v)), breadth_ratio=(cov[g] / glen[g]) / exp if exp else np.nan))
    R = pd.DataFrame([r for r in rows if r["sample_code"] == s])
    for genus, flag in [("Cutibacterium", "cuti_detected"), ("Staphylococcus", "staph_detected")]:
        if not S.at[s, flag]: continue
        r = R[R.genus == genus] if len(R) else R
        n = int(r.reads.sum()) if len(r) else 0
        if n < 10:
            verd.append(dict(sample_code=s, genus=genus, genus_reads=n, top_species="", top_share=np.nan, median_identity=np.nan,
                             breadth_ratio=np.nan, verdict="too few reads", failed="a")); continue
        top = r.sort_values("reads", ascending=False).iloc[0]
        fail = ("c" if top.median_identity < 0.99 else "") + ("d" if not top.breadth_ratio >= 0.75 else "")
        verd.append(dict(sample_code=s, genus=genus, genus_reads=n, top_species=top.species, top_share=top.reads / n,
                         median_identity=top.median_identity, breadth_ratio=top.breadth_ratio,
                         verdict=("confirmed " + top.species) if not fail else "not confirmed", failed=fail))
pd.DataFrame(rows).merge(S, left_on="sample_code", right_index=True).to_csv(f"{W}/results/all_per_sample_species.tsv", sep="\t", index=False)
V = pd.DataFrame(verd).merge(S, left_on="sample_code", right_index=True)
V.to_csv(f"{W}/results/all_verdicts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
for genus in ["Cutibacterium", "Staphylococcus"]:
    v = V[V.genus == genus]
    print(f"\n== {genus}: {len(v)} samples detected by the atlas"); print(v.verdict.value_counts().to_string())
    print("failed tests among 'not confirmed':", v[v.verdict == "not confirmed"].failed.value_counts().to_dict())
    c = v[v.verdict.str.startswith("confirmed")]
    print("confirmed samples by country:", c.country_name.value_counts().to_dict())
print("DONE")
