#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# verify_slides.py
# Purpose: second, independent check of the slide figures. Standard library
#          only: no pandas, no numpy and no import from any earlier script.
#          Sample metadata comes from results/09_tables/ sample_metadata.tsv,
#          Kraken2 counts from the raw reports, healthy detections from
#          atlas/tables/.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/verify_slides.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/verify_slides.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""verify_slides.py - second, independent check of the slide figures. Standard library only: no pandas,
no numpy and no import from any earlier script. Sample metadata comes from results/09_tables/
sample_metadata.tsv, Kraken2 counts from the raw reports, healthy detections from atlas/tables/.
"""
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parent.parent
ROOT = A.parent
C = A / "C_contam_misassign"
csv.field_size_limit(10 ** 8)


def rows(p):
    with open(p) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


md = {r["sample_code"]: r for r in rows(ROOT / "results/09_tables/sample_metadata.tsv")}
sa = {r["sample_code"]: r for r in rows(C / "tables/samples_all.tsv")}
print("metadata samples", len(md), "samples_all", len(sa), "same set", set(md) == set(sa))
bad = [k for k in sa if (md[k]["country_name"], md[k]["dna_prep"], md[k]["tissue_name"]) != (sa[k]["country_name"], sa[k]["dna_prep"], sa[k]["tissue_name"])]
print("country/prep/tissue disagreements:", len(bad), bad[:5])
print("disease_status in metadata:", Counter(r["disease_status"] for r in md.values()))
print("Spain by disease/tissue/prep:", sorted(Counter((r["disease_status"], r["tissue_name"], r["dna_prep"]) for r in md.values() if r["country_name"] == "Spain").items()))

print("\n-- foot_status_slide: against atlas tables")
atl = {r["taxon_name"]: r for r in rows(ROOT / "atlas/tables/atlas_genus.tsv") if r["tissue"] == "foot"}
long_ = defaultdict(set)
det_rows = list(rows(ROOT / "atlas/tables/detections_genus_long.tsv"))
print("detections_genus_long columns:", list(det_rows[0])[:12])
hf = {k for k, r in sa.items() if r["tissue"] == "healthy_foot"}
for r in det_rows:
    if r["sample_code"] in hf and str(r.get("detected", "True")) in ("True", "true", "1"):
        long_[r.get("taxon_name") or r.get("taxon_id")].add(r["sample_code"])
err = 0
for r in sorted(rows(HERE.parent / "contamination_categories.tsv"), key=lambda x: -int(x["n_detected"]))[:25]:
    a = atl[r["taxon_name"]]
    k, n = int(a["n_detected"]), int(a["n_samples"])
    ok = int(r["n_detected"]) == k and int(r["n_samples"]) == n and int(r["n_blast_approved"]) == int(float(a["n_blast_approved"]))
    alt = len(long_.get(r["taxon_name"], ()))
    if not ok or (alt and alt != k):
        err += 1
        print("MISMATCH", r["taxon_name"], r["n_detected"], k, r["n_blast_approved"], a["n_blast_approved"], alt)
print("foot rows checked, errors:", err)

print("\n-- tissue figure: raw Kraken2 reports for every Spanish sample in it")
TID = {"Acinetobacter": "469", "Stenotrophomonas": "40323", "Psychrobacter": "497"}
gc = defaultdict(dict)
for r in rows(C / "tables/genus_counts_long.tsv"):
    if r["taxon_name"] in TID:
        gc[r["taxon_name"]][r["sample_code"]] = r


def group(k):
    r = md[k]
    if sa[k]["tissue"] == "healthy_foot":
        return "Healthy foot, native"
    if sa[k]["group"] == "tumour":
        return "Tumour haemolymph, " + ("native" if r["dna_prep"] == "native" else "WGA")
    if sa[k]["group"] == "host":
        return "Host tissue of tumour animals, native" if r["dna_prep"] == "native" else None
    if r["tissue_name"] == "haemolymph":
        return "Healthy haemolymph, WGA"
    return None


spain = [k for k in md if md[k]["country_name"] == "Spain" and group(k)]
print("Spanish samples in figure", len(spain), Counter(group(k) for k in spain))
mism = 0
leg = Counter()
calc = defaultdict(lambda: [0, 0])
for k in spain:
    rep = {}
    for line in open(ROOT / f"results/05_kraken2/{k}.kraken2.report"):
        f = line.rstrip("\n").split("\t")
        rep[f[4]] = int(f[1])
    for g, t in TID.items():
        kr = rep.get(t, 0)
        x = gc[g].get(k)
        tab = int(float(x["kraken_reads"])) if x else 0
        if kr != tab:
            mism += 1
        det = bool(x) and x["detected"] == "True"
        calc[(g, group(k))][1] += 1
        calc[(g, group(k))][0] += det
        Nk, Nm = float(sa[k]["N_kraken"]), float(sa[k]["N_merged"])
        m = float(x["merged_reads"]) if x else 0
        kleg = kr >= 10 and Nk > 0 and kr / Nk >= .01
        mleg = m >= 10 and Nm > 0 and m / Nm >= .01
        if det and not (kleg or mleg):
            leg["detected, neither Kraken nor merged leg (Kaiju leg only)"] += 1
        if not det and (kleg or mleg):
            leg["NOT detected though a leg passes"] += 1
        if det and (kleg or mleg):
            leg["detected, leg confirmed"] += 1
print("report vs table Kraken count mismatches:", mism, "| rule check:", dict(leg))
e = 0
for r in rows(HERE.parent / "figures/tissue_vs_cancer_spain.tsv"):
    c_ = calc[(r["genus"], r["group"])]
    if [int(r["k"]), int(r["n"])] != c_:
        e += 1
        print("MISMATCH", r["genus"], r["group"], r["k"], r["n"], c_)
print("Spain figure rows errors:", e)

print("\n-- dilution figure: plain-Python ranks, axis limits")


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


def pearson(a, b):
    n = len(a)
    ma_, mb = sum(a) / n, sum(b) / n
    sab = sum((x - ma_) * (y - mb) for x, y in zip(a, b))
    return sab / math.sqrt(sum((x - ma_) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))


cnt = defaultdict(dict)
for r in rows(C / "tables/genus_counts_long.tsv"):
    if r["taxon_name"] in ("Cutibacterium", "Vibrio") and r["sample_code"] in hf:
        cnt[r["taxon_name"]][r["sample_code"]] = float(r["merged_reads"])
for g in ("Cutibacterium", "Vibrio"):
    sh, lo, xs = [], [], []
    low = high = 0
    for k in hf:
        N = float(sa[k]["N_merged"])
        c_ = cnt[g].get(k, 0)
        if N <= 0 or c_ <= 0:
            continue
        pct = c_ / N * 100
        load = N / float(sa[k]["raw_pairs"]) * 1e6
        low += pct < 1e-3
        high += pct > 120
        xs.append(load)
        if c_ >= 5:
            sh.append(math.log(c_ / N))
            lo.append(math.log(load))
    print(g, "rho", round(pearson(ranks(sh), ranks(lo)), 3), "n", len(sh), "| of", len(xs), "points: below y axis", low, "above", high, "x range", round(min(xs), 2), round(max(xs), 1))

print("\n-- pairs: raw Bracken")
pairs = list(rows(A / "A_stats_depth/paired_all_tiers/pairs_with_caveats.tsv"))
br = {}


def bracken(k):
    if k not in br:
        br[k] = {r["taxonomy_id"]: float(r["new_est_reads"]) for r in rows(ROOT / f"results/06_bracken/{k}.bracken.genus.tsv")}
    return br[k]


cm = {r["sample_code"]: r for r in rows(A / "A_stats_depth/paired_all_tiers/clr_matrix_all38_bracken_genus.tsv")}
ids = [c for c in next(iter(cm.values())) if c not in ("sample_code", "role")]


def clr(k, t, pc=.5):
    b = bracken(k)
    v = [math.log(b.get(i, 0) + pc) for i in ids]
    return math.log(b.get(t, 0) + pc) - sum(v) / len(v)


for lab, ps in (("all38", pairs), ("Spain", [p for p in pairs if p["country"] == "Spain"]), ("Spain tiers 1-3", [p for p in pairs if p["country"] == "Spain" and int(p["tier"]) <= 3])):
    for g, t in TID.items():
        d = sorted(clr(p["tumour_code"], t) - clr(p["host_code"], t) for p in ps)
        med = (d[len(d) // 2] + d[(len(d) - 1) // 2]) / 2
        print(f"{lab}: {g} lower {sum(x < 0 for x in d)}/{len(d)}, median fold {math.exp(-med):.1f}")

print("\n-- tissue-pair skin check, native pairs (tiers 1-2), reads per sequenced pair")
for g in ("Cutibacterium", "Staphylococcus"):
    x = {r["sample_code"]: float(r["merged_reads"]) for r in rows(C / "tables/genus_counts_long.tsv") if r["taxon_name"] == g}
    d = []
    for p in pairs:
        if int(p["tier"]) <= 2:
            t, h = p["tumour_code"], p["host_code"]
            d.append(math.log((x.get(t, 0) + .5) / float(sa[t]["raw_pairs"])) - math.log((x.get(h, 0) + .5) / float(sa[h]["raw_pairs"])))
    print(g, "tumour higher in", sum(v > 0 for v in d), "of", len(d))
d = []
for p in pairs:
    if int(p["tier"]) <= 2:
        t, h = p["tumour_code"], p["host_code"]
        d.append(float(sa[t]["N_merged"]) / float(sa[t]["raw_pairs"]) / (float(sa[h]["N_merged"]) / float(sa[h]["raw_pairs"])))
print("microbial load tumour/host, native pairs: lower in", sum(v < 1 for v in d), "of", len(d))
