#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# species_pick.py
# Purpose: samples for the read-level species check: native healthy foot; for
#          each country with >= 3 detections, the sample with most Kraken2
#          reads in the genus; at most 8 per genus.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/species_pick.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/species_pick.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""species_pick.py - samples for the read-level species check: native healthy foot; for each country
with >= 3 detections, the sample with most Kraken2 reads in the genus; at most 8 per genus."""
import sys
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True
A = Path(__file__).resolve().parents[2]
C = A / "C_contam_misassign"
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
s = s[(s.tissue == "healthy_foot") & (s.dna_prep == "native")]
TAX = {"Acinetobacter": 469, "Pseudomonas": 286, "Stenotrophomonas": 40323, "Psychrobacter": 497}
for n, t in TAX.items():
    x = g[(g.taxon_name == n) & g.detected.astype(bool) & g.sample_code.isin(s.index)].copy()
    x["country"] = x.sample_code.map(s.country_name)
    keep = x.groupby("country").filter(lambda d: len(d) >= 3)
    top = keep.sort_values("kraken_reads", ascending=False).groupby("country").head(1).head(8)
    print(n, t, ",".join(top.sample_code), ",".join(top.country), ",".join(top.kraken_reads.astype(int).astype(str)), sep="\t")
