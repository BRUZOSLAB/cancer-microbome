#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 04a_make_tasks.py
# Purpose: choose the samples for the read-level checks (T4 (3), T5 (a)-(c)).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/04a_make_tasks.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/04a_make_tasks.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""04a_make_tasks.py - choose the samples for the read-level checks (T4 (3), T5 (a)-(c)).

Per taxon: the samples with the most Kraken2 clade reads among all 563 (kraken_reads in
tables/genus_counts_long.tsv), at least MIN_READS. T5 targets: top 8, plus the
sample with the highest Kraken2-only relative abundance (the "~96%" sample) and the
best non-healthy sample. T4 taxa: top 3 native + top 1 WGA sample.
Writes work/tasks.tsv: set, taxid, sample, kraken_reads, why.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import pandas as pd

C = Path(__file__).resolve().parent.parent
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
g = g.join(s[["dna_prep", "group"]], on="sample_code")
MIN_READS = 30
T5 = {"Renibacterium": 1645, "Leclercia": 83654, "Endozoicomonas": 305899}
T4 = {"Cutibacterium": 1912216, "Staphylococcus": 1279, "Corynebacterium": 1716, "Streptococcus": 1301,
      "Enterococcus": 1350, "Micrococcus": 1269, "Kocuria": 57493, "Bacteroides": 816}
rows = []
for name, tid in T5.items():
    x = g[(g.taxon_id == tid) & (g.kraken_reads >= MIN_READS)].sort_values("kraken_reads", ascending=False)
    pick = {r.sample_code: "top_reads" for r in x.head(8).itertuples()}
    hi = x.sort_values("kraken_rel", ascending=False).iloc[0].sample_code
    pick.setdefault(hi, "highest_kraken_rel")
    if hi in pick and pick[hi] == "top_reads":
        pick[hi] = "top_reads;highest_kraken_rel"
    nh = x[x.group != "healthy"]
    if len(nh):
        pick.setdefault(nh.iloc[0].sample_code, "top_non_healthy")
    nat = x[x.dna_prep == "native"]
    for r in nat.head(3).itertuples():
        pick.setdefault(r.sample_code, "top_native")
    for smp, why in pick.items():
        rows.append((name, tid, smp, int(x.set_index("sample_code").kraken_reads[smp]), why))
for name, tid in T4.items():
    x = g[(g.taxon_id == tid) & (g.kraken_reads >= MIN_READS)].sort_values("kraken_reads", ascending=False)
    pick = {}
    for r in x[x.dna_prep == "native"].head(3).itertuples():
        pick[r.sample_code] = "top_native"
    for r in x[x.dna_prep == "wga"].head(1).itertuples():
        pick[r.sample_code] = "top_wga"
    for smp, why in pick.items():
        rows.append((name, tid, smp, int(x.set_index("sample_code").kraken_reads[smp]), why))
out = pd.DataFrame(rows, columns=["set", "taxid", "sample", "kraken_reads", "why"])
(C / "work").mkdir(exist_ok=True)
out.to_csv(C / "work/tasks.tsv", sep="\t", index=False)
print(out.to_string())
