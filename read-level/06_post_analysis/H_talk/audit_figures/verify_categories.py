#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# verify_categories.py
# Purpose: second check of contamination_categories.tsv and the final dilution
#          axis. Standard library only. Flags and BLAST counts come from
#          atlas/tables/atlas_genus.tsv (not the file the table was built
#          from), human-strain tags from t4_verdicts.tsv, decontam from
#          decontam_all_genera.tsv, rho from raw counts.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/verify_categories.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/verify_categories.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""verify_categories.py - second check of contamination_categories.tsv and the final dilution axis. Standard
library only. Flags and BLAST counts come from atlas/tables/atlas_genus.tsv (not the file the table was built
from), human-strain tags from t4_verdicts.tsv, decontam from decontam_all_genera.tsv, rho from raw counts."""
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parent.parent
C = A / "C_contam_misassign"
csv.field_size_limit(10 ** 8)


def rows(p):
    with open(p) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


T = list(rows(HERE.parent / "contamination_categories.tsv"))
atl = {r["taxon_id"]: r for r in rows(A.parent / "atlas/tables/atlas_genus.tsv") if r["tissue"] == "foot"}
tag = {r["taxon_id"]: r["evidence_tags"] for r in rows(C / "tables/t4_verdicts.tsv")}
dec = defaultdict(list)
for r in rows(C / "tables/decontam_all_genera.tsv"):
    if r["set"] in ("native", "native_ge5"):
        dec[r["taxon_id"]].append(float(r["decontam_p_load"]))
print("rows", len(T), "atlas foot rows", len(atl))
b = lambda v: v == "True"
err = Counter()
for r in T:
    a = atl[r["taxon_id"]]
    f = a["flags"] if a["flags"] != "nan" else ""
    if b(r["kit_list"]) != ("reagent_list" in f):
        err["kit"] += 1
    if b(r["varies_by_run"]) != ("flowcell_batch" in f):
        err["run"] += 1
    if b(r["origin_unknown"]) != ("verify_origin" in f):
        err["origin"] += 1
    if b(r["animal_reads"]) != ("animal_dna" in f):
        err["animal"] += 1
    if int(r["n_detected"]) != int(a["n_detected"]) or int(r["n_blast_approved"]) != int(float(a["n_blast_approved"])):
        err["counts"] += 1
    if b(r["no_blast"]) != (int(float(a["n_blast_approved"])) / max(int(a["n_detected"]), 1) < .25):
        err["no_blast"] += 1
    if b(r["human_strain"]) != ("R" in tag.get(r["taxon_id"], "")):
        err["human"] += 1
    if dec[r["taxon_id"]] and b(r["decontam_call"]) != (min(dec[r["taxon_id"]]) < .1):
        err["decontam"] += 1
print("category disagreements:", dict(err))
print("no decontam row (too rare to test):", sum(not dec[r["taxon_id"]] for r in T), "; of those marked as call:", sum(b(r["decontam_call"]) for r in T if not dec[r["taxon_id"]]))


def ranks(v):
    o = sorted(range(len(v)), key=v.__getitem__)
    out = [0.0] * len(v)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for q in range(i, j + 1):
            out[o[q]] = (i + j) / 2 + 1
        i = j + 1
    return out


def pearson(a, b_):
    n = len(a)
    ma, mb = sum(a) / n, sum(b_) / n
    return sum((x - ma) * (y - mb) for x, y in zip(a, b_)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b_))


sa = {r["sample_code"]: r for r in rows(C / "tables/samples_all.tsv") if r["tissue"] == "healthy_foot"}
top = sorted(T, key=lambda r: -int(r["n_detected"]))[:25]
ids = {r["taxon_id"] for r in top}
cnt = defaultdict(dict)
for r in rows(C / "tables/genus_counts_long.tsv"):
    if r["taxon_id"] in ids and r["sample_code"] in sa:
        cnt[r["taxon_id"]][r["sample_code"]] = float(r["merged_reads"])
bad = 0
for r in top:
    x, y = [], []
    for k, c_ in cnt[r["taxon_id"]].items():
        if c_ >= 5:
            N = float(sa[k]["N_merged"])
            x.append(math.log(c_ / N))
            y.append(math.log(N / float(sa[k]["raw_pairs"]) * 1e6))
    rho = pearson(ranks(x), ranks(y))
    if abs(rho - float(r["rho_ge5"])) > 1e-3 or len(x) != int(float(r["n_ge5"])) or b(r["dilutes"]) != (rho <= -.40 and rho < float(r["null_lo"])):
        bad += 1
        print("DIFF", r["taxon_name"], rho, r["rho_ge5"], len(x), r["n_ge5"], r["dilutes"])
print("top-25 rho and dilutes disagreements:", bad)
for g, tid in (("Cutibacterium", "1912216"), ("Vibrio", "662")):
    vals = [c_ / float(sa[k]["N_merged"]) * 100 for k, c_ in cnt[tid].items() if c_ > 0]
    print(g, "points", len(vals), "min share %", round(min(vals), 6), "below 0.0003:", sum(v < 3e-4 for v in vals), "above 120:", sum(v > 120 for v in vals))
print("status counts", Counter(r["status"] for r in T))
print("top-25 status", Counter(r["status"] for r in top))
