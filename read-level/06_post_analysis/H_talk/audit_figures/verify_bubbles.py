#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# verify_bubbles.py
# Purpose: second check of the two bubble maps, standard library only.
#          Countries from results/09_tables/sample_metadata.tsv, flowcells from
#          samples_all.tsv, detection and shares from
#          C_contam_misassign/tables/genus_counts_long.tsv (not the atlas table
#          the maps were built from).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/verify_bubbles.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/verify_bubbles.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""verify_bubbles.py - second check of the two bubble maps, standard library only. Countries from
results/09_tables/sample_metadata.tsv, flowcells from samples_all.tsv, detection and shares from
C_contam_misassign/tables/genus_counts_long.tsv (not the atlas table the maps were built from)."""
import csv
import statistics as st
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parent.parent
C = A / "C_contam_misassign"
csv.field_size_limit(10 ** 8)


def rows(p):
    with open(p) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


md = {r["sample_code"]: r for r in rows(A.parent / "results/09_tables/sample_metadata.tsv")}
sa = {r["sample_code"]: r for r in rows(C / "tables/samples_all.tsv")}
BATCH = {"HMT73CCXX", "HNN5MDSXY", "HNTVHDSXY", "HTH7TDSXY"}
foot = {k for k, r in md.items() if r["disease_status"] == "healthy" and r["tissue_name"] == "foot"}
keep = {k for k in foot if sa[k]["flowcell"] not in BATCH}
print("foot", len(foot), "kept", len(keep), "left out", len(foot - keep))
N = defaultdict(int)
for k in keep:
    N[md[k]["country_name"]] += 1
det = defaultdict(list)
tissue = defaultdict(list)
for r in rows(C / "tables/genus_counts_long.tsv"):
    if r["detected"] != "True":
        continue
    k = r["sample_code"]
    if k in keep:
        det[(r["taxon_id"], md[k]["country_name"])].append(float(r["merged_rel"]))
    if md[k]["disease_status"] == "healthy":
        tissue[(r["taxon_id"], md[k]["tissue_name"])].append(float(r["merged_rel"]))
TN = defaultdict(int)
for k, r in md.items():
    if r["disease_status"] == "healthy":
        TN[r["tissue_name"]] += 1
for name, key, nn, data in (("country", "bubble_country_status", N, det), ("tissue", "bubble_tissue_status", TN, tissue)):
    t = list(rows(HERE.parent / f"figures/{key}.tsv"))
    bad_k = bad_n = bad_m = 0
    for r in t:
        k_, n_, c = int(float(r["k"])), int(float(r["n"])), r["column"]
        v = data.get((r["taxon_id"], c), [])
        if n_ != nn[c]:
            bad_n += 1
        if k_ != len(v):
            bad_k += 1
            print("  k", r["taxon_name"], c, k_, len(v))
        if v and r["median_rel"] and abs(float(r["median_rel"]) - st.median(v)) > 1e-4 and c != "haemolymph":
            bad_m += 1
            print("  med", r["taxon_name"], c, r["median_rel"], round(st.median(v), 5))
    print(name, "cells", len(t), "| n errors", bad_n, "| k errors", bad_k, "| median errors", bad_m)
print("n per country", dict(sorted(N.items())))
