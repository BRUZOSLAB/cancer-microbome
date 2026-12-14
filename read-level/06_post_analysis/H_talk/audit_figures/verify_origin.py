#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# verify_origin.py
# Purpose: second, independent check of the origin results. Standard library
#          only.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/verify_origin.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/verify_origin.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""verify_origin.py - second, independent check of the origin results. Standard library only.

Sources differ from the first pass: foot detections come from atlas/tables/detections_genus_long.tsv (not genus_counts_long.tsv),
year from results/09_tables/sample_metadata.tsv, flowcell from manifests/flowcell_map.tsv (the lane with most reads), tumour and
host reads from the raw Kraken reports (clade reads), totals from the raw .idxstats files. The run and place tests use a
different statistic (stratified chi-square, no depth covariate) and own shuffles.
"""
import csv
import glob
import math
import os
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
T = HERE.parent
A = T.parent
ROOT = A.parent
csv.field_size_limit(10 ** 8)
ETHANOL = ("ICCE", "IDCE", "ITCE", "IXCE", "IWCE")
FOCUS = {"Acinetobacter": 469, "Pseudomonas": 286, "Stenotrophomonas": 40323, "Psychrobacter": 497, "Leclercia": 83654, "Chryseobacterium": 59732,
         "Vibrio": 662, "Endozoicomonas": 305899, "Shewanella": 22, "Cutibacterium": 1912216, "Staphylococcus": 1279, "Bradyrhizobium": 374}


def rows(p):
    with open(p) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


meta = {r["sample_code"]: r for r in rows(ROOT / "results/09_tables/sample_metadata.tsv")}
foot = [c for c, r in meta.items() if r["disease_status"] == "healthy" and r["tissue_name"] == "foot"]
print("healthy foot in metadata:", len(foot))

print("\n== totals ==")
tot = {}
for f in glob.glob(str(ROOT / "fastq_from_bam/*.idxstats")):
    s = 0
    with open(f) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            s += int(c[2]) + int(c[3])
    tot[os.path.basename(f)[:-9]] = s / 2
lt = {r["sample_code"]: r for r in rows(T / "library_totals.tsv")}
bam = [c for c, r in meta.items() if r["source"] == "BAM"]
bad = [c for c in bam if abs(float(lt[c]["total_pairs"]) - tot[c]) > 1]
fq = [c for c, r in lt.items() if r["source"] == "FASTQ" and float(r["total_pairs"]) != float(r["raw_pairs"])]
print("BAM libraries", len(bam), "| total disagreements", len(bad), "| FASTQ with total != raw", len(fq))
print("median raw/true for BAM:", round(sorted(float(lt[c]["raw_pairs"]) / tot[c] for c in bam)[len(bam) // 2], 4))

print("\n== detections from the atlas long table ==")
det = defaultdict(set)
reads = defaultdict(dict)
for r in rows(ROOT / "atlas/tables/detections_genus_long.tsv"):
    tid = int(r["taxon_id"])
    if r["detected"] == "True":
        det[tid].add(r["sample_code"])
    reads[tid][r["sample_code"]] = int(float(r["merged_reads"] or 0))
early = {c for c in foot if int(meta[c]["sampling_year"]) <= 2018}
late = set(foot) - early
lanes = defaultdict(Counter)
for r in rows(ROOT / "manifests/flowcell_map.tsv"):
    lanes[r["sample_code"]][r["flowcell"]] += int(r["reads"])
flow = {c: v.most_common(1)[0][0] for c, v in lanes.items()}
print("foot samples without a flowcell:", [c for c in foot if c not in flow])
fc = {c: flow[c] for c in foot}
by_fc = defaultdict(set)
for c in foot:
    by_fc[fc[c]].add(c)
both = {k for k, v in by_fc.items() if v & early and v & late}
se = {c for c in early if fc[c] in both}
sl = {c for c in late if fc[c] in both}
print(f"early {len(early)} late {len(late)} | flowcells with both {len(both)} | same-flowcell early {len(se)} late {len(sl)}")
first = {r["genus"]: r for r in rows(T / "origin_era.tsv")}
bad = 0
for g, t in FOCUS.items():
    d = det[t] & set(foot)
    a, b, c_, e = len(d & early), len(d & late), 100 * len(d & se) / len(se), 100 * len(d & sl) / len(sl)
    f = first[g]
    ok = f["all_early"] == f"{a}/{len(early)}" and f["all_late"] == f"{b}/{len(late)}" and abs(float(f["same_fc_early_%"]) - c_) < .06 and abs(float(f["same_fc_late_%"]) - e) < .06
    bad += not ok
    print(f"{g:18s} {a}/{len(early)} vs {b}/{len(late)} | same flowcell {c_:.1f}% vs {e:.1f}% | {'agrees' if ok else 'DISAGREES ' + str(f)}")
print("era disagreements:", bad)

print("\n== paired: tumour vs host ==")
pairs = list(rows(ROOT / "results/10_pairs/pairs.tsv"))


def kraken(code):
    out = {}
    with open(ROOT / f"results/05_kraken2/{code}.kraken2.report") as fh:
        for line in fh:
            c = line.split("\t")
            out[int(c[4])] = int(c[1])
    return out


kr = {c: kraken(c) for p in pairs for c in (p["tumour_code"], p["host_code"])}
ctab = {}
with open(A / "A_stats_depth/paired_all_tiers/clr_matrix_all38_bracken_genus.tsv") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        ctab[r["sample_code"]] = r
for g, k in (("Acinetobacter", "469"), ("Stenotrophomonas", "40323"), ("Psychrobacter", "497")):
    res = Counter()
    for p in pairs:
        lower = float(ctab[p["tumour_code"]][k]) < float(ctab[p["host_code"]][k])
        has = kr[p["host_code"]].get(int(k), 0) >= 10
        eth = p["host_code"][:4] in ETHANOL
        res["all", lower] += 1
        res["has" if has else "lacks", lower] += 1
        res["ethanol" if eth else "other", lower] += 1
    txt = lambda n: f"{res[n, True]}/{res[n, True] + res[n, False]}"
    print(f"{g:18s} all {txt('all')} | host >= 10 Kraken reads {txt('has')} | host fewer {txt('lacks')} | ethanol {txt('ethanol')} | other {txt('other')}")
nat = [p for p in pairs if p["tumour_prep"] == "native" and p["host_prep"] == "native"]
same = [p for p in nat if meta[p["tumour_code"]]["source"] == meta[p["host_code"]]["source"]]
size = lambda c: tot.get(c, float(lt[c]["raw_pairs"]))
for g in ("Cutibacterium", "Staphylococcus", "Acinetobacter", "Stenotrophomonas", "Psychrobacter", "Vibrio", "Bradyrhizobium"):
    t = FOCUS[g]
    u = d = su = sd = 0
    for p in nat:
        a, b = kr[p["tumour_code"]].get(t, 0) / size(p["tumour_code"]), kr[p["host_code"]].get(t, 0) / size(p["host_code"])
        u += a > b
        d += a < b
        if p in same:
            su += a > b
            sd += a < b
    print(f"{g:18s} per true pair, native {len(nat)}: {u} up {d} down | same source {len(same)}: {su} up {sd} down")

print("\n== run and place, other statistic: stratified chi-square, no covariate, 2,000 shuffles ==")


def chi(lab, y, strata):
    s = 0.0
    for st, idx in strata.items():
        tot_n, tot_k = len(idx), sum(y[i] for i in idx)
        if tot_k in (0, tot_n):
            continue
        n, k = Counter(), Counter()
        for i in idx:
            n[lab[i]] += 1
            k[lab[i]] += y[i]
        pr = tot_k / tot_n
        for g in n:
            e = n[g] * pr
            s += (k[g] - e) ** 2 / (e * (1 - pr))
    return s


def test(y, lab, strata, rng, B=2000):
    obs = chi(lab, y, strata)
    keep = list(lab)
    b = 0
    for _ in range(B):
        w = list(keep)
        for idx in strata.values():
            v = [keep[i] for i in idx]
            rng.shuffle(v)
            for i, x in zip(idx, v):
                w[i] = x
        b += chi(w, y, strata) >= obs
    return (b + 1) / (B + 1)


codes = sorted(foot)
place = [meta[c]["location_name"] + "_" + meta[c]["sampling_year"] for c in codes]
run = [flow[c] for c in codes]
sp, sr = defaultdict(list), defaultdict(list)
for i, (p, r) in enumerate(zip(place, run)):
    sp[p].append(i)
    sr[r].append(i)
rng = random.Random(20261102)
o = {int(r["taxon_id"]): r for r in rows(T / "origin_tests.tsv")}
for g, t in FOCUS.items():
    y = [int(c in det[t]) for c in codes]
    pr = test(y, run, sp, rng)
    pp = test(y, place, sr, rng)
    print(f"{g:18s} run p {pr:.4f} (first pass q {float(o[t]['q_run_det']):.3f}) | place p {pp:.4f} (first pass q {float(o[t]['q_place_det']):.3f})")

print("\n== statuses re-derived from the table ==")
c = list(rows(T / "contamination_categories.tsv"))
b = lambda v: v == "True"
RUN = {"Brevundimonas", "Agrobacterium"}
err = 0
cnt = Counter()
for r in c:
    if r["contamination_risk"] == "high" or r["taxon_name"] in RUN:
        s = "looks like contamination"
    elif b(r["no_blast"]):
        s = "unconfirmed"
    elif b(r["lab_like"]):
        s = "looks like contamination"
    elif b(r["collection_batch"]):
        s = "follows collection batch"
    elif any(b(r[k]) for k in ("kit_list", "varies_by_run", "origin_unknown", "dilutes", "decontam_call")):
        s = "origin open"
    else:
        s = "no contamination flag"
    err += s != r["status"]
    cnt[s] += 1
    if int(r["n_detected"]) != len(det[int(r["taxon_id"])] & set(foot)):
        err += 1
print("rows", len(c), "| status or count errors", err, "|", dict(cnt))
print("batch genera:", [r["taxon_name"] for r in c if r["status"] == "follows collection batch"])
print("lab-like:", [r["taxon_name"] for r in c if b(r["lab_like"])])
top = c[:25]
print("top 25:", dict(Counter(r["status"] for r in top)))
print("\n== figure text against the table ==")
fig = list(rows(T / "figures/foot_claims_slide.tsv"))
tab = {r["taxon_name"]: r for r in c}
e = 0
for r in fig:
    x = tab[r["taxon_name"]]
    nums = re.findall(r"[−-]?\d+\.?\d*", r["why"].replace("−", "-"))
    if r["status"] == "unconfirmed" and nums != [x["n_blast_approved"], x["n_detected"]]:
        e += 1
    if r["status"] == "follows collection batch" and [float(n) for n in nums] != [round(float(x["early_pct"])), round(float(x["late_pct"]))]:
        e += 1
    if r["status"] == "looks like contamination" and abs(float(nums[0]) - float(x["rho_ge5"])) > .006:
        e += 1
print("rows", len(fig), "| text errors", e)
