#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 12_mask.py
# Purpose: Build refs/panel_mask.tsv (contig, start, end, source): panel
#          regions excluded from counting.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/12_mask.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/12_mask.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Build refs/panel_mask.tsv (contig, start, end, source): panel regions excluded from counting.

Sources
  kraken2_nontarget : 5-kb windows of panel genomes assigned by Kraken2 standard-16 (conf 0.1) to a
                      non-target taxon (refs/contam_windows.tsv; human windows in P. olseni/M. mackini)
  host_tile         : 150-bp panel tiles (step 50) aligning to the cockle host reference host_v2 at
                      >= 90% identity over >= 50% of the tile
  purecockle        : panel positions hit (>= 90% identity, >= 50% cover, entropy >= ENT_MIN) by any of
                      the 2,000,000 pure-cockle fragments (calibration/false_positive_floor), +-150 bp
Intervals are merged per contig.
"""
import gzip, os, re
import pandas as pd

F = os.environ.get("F", (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/F_parasite_viral"))
ENT_MIN = float(os.environ.get("ENT_MIN", 4.5))
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
iv = []
for r in pd.read_csv(f"{F}/refs/contam_windows.tsv", sep="\t", names=["contig", "start", "end", "taxid"]).itertuples():
    iv.append((r.contig, r.start, r.end, "kraken2_nontarget"))
p = f"{F}/refs/panel_tiles_vs_host.tsv.gz"
n_tiles = 0
if os.path.exists(p):
    with gzip.open(p, "rt") as fh:
        for line in fh:
            q, cig, nm = line.rstrip("\n").split("\t")[:3]
            c = CIG.findall(cig)
            M = sum(int(n) for n, o in c if o in "M=X")
            I = sum(int(n) for n, o in c if o == "I")
            D = sum(int(n) for n, o in c if o == "D")
            rl = sum(int(n) for n, o in c if o in "MIS=XH")
            NM = int(nm.split(":")[-1]) if nm.startswith("NM") else 0
            ident = 1 - NM / (M + I + D) if M + I + D else 0
            if ident >= 0.90 and (M + I) / rl >= 0.5:
                contig, rng = q.rsplit("_sliding:", 1)
                s, e = map(int, rng.split("-"))
                iv.append((contig, s, e, "host_tile"))
                n_tiles += 1
pc = pd.read_csv(f"{F}/refs/purecockle.mates.tsv.gz", sep="\t")
pc = pc[(pc.best_ident >= 0.90) & (pc.best_qcov >= 0.5) & (pc.entropy3 >= ENT_MIN)]
for r in pc.itertuples():
    iv.append((r.best_contig, max(1, r.best_pos - 150), r.best_pos + 300, "purecockle"))
d = pd.DataFrame(iv, columns=["contig", "start", "end", "source"]).sort_values(["contig", "start"])
out = []
for c, g in d.groupby("contig"):
    cs, ce, src = None, None, set()
    for r in g.itertuples():
        if cs is None or r.start > ce:
            if cs is not None:
                out.append((c, cs, ce, ",".join(sorted(src))))
            cs, ce, src = r.start, r.end, {r.source}
        else:
            ce = max(ce, r.end)
            src.add(r.source)
    out.append((c, cs, ce, ",".join(sorted(src))))
m = pd.DataFrame(out, columns=["contig", "start", "end", "source"])
m["group"] = m.contig.str.split("__").str[0]
m["length"] = m.end - m.start + 1
m.to_csv(f"{F}/refs/panel_mask.tsv", sep="\t", index=False)
print("host tiles passing:", n_tiles)
print(m.groupby(["group"]).agg(n=("length", "size"), bp=("length", "sum")))
