#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# batch_confounding.py
# Purpose: Test whether sequencing batch (flowcell, lane) is associated with
#          disease status and with the microbial readout, and whether tumor and
#          host of each pair share a flowcell.
# Inputs:  batch.tsv (argument 1); results/ (CaMi run 1);
#          manifests/ena_metadata.tsv.
# Outputs: Report on stdout (saved as batch_report.txt).
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/01_batch_confounding/batch_confounding.py read-level/05_early_qc_and_reports/01_batch_confounding/batch.tsv > batch_report.txt
# Note:    DATA, if set, overrides COCKLE_ROOT.
# ------------------------------------------------------------------------------
"""
batch_confounding.py - test whether sequencing batch is confounded with disease
status, and whether batch drives the microbiome signal.

Confounding needs BOTH legs to be true:
    (A) batch is associated with disease status, AND
    (B) batch is associated with the microbiome readout
Either leg alone is harmless. Both together can manufacture a result.

The paired design is checked separately and matters most: if a tumour and its
matched host sit on the SAME flowcell/lane, batch cancels inside the pair and
cannot drive the paired test at all. If they sit on different ones, it can.

Batch identity comes from the read group inside each submitted BAM header
(ID:<FLOWCELL>.<LANE>), not from the ENA metadata, whose lane/flowcell columns
are entirely NA.
"""
from __future__ import annotations
import sys, os, glob, json
from collections import defaultdict, Counter
import numpy as np
from scipy import stats

DATA  = os.environ.get("DATA", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
BATCH = sys.argv[1] if len(sys.argv) > 1 else "/tmp/batch.tsv"
RES   = os.path.join(DATA, "results")
META  = os.path.join(DATA, "manifests", "ena_metadata.tsv")
RNG   = np.random.default_rng(11)
NPERM = 20000

def hdr(t):
    print("\n" + "=" * 74); print(t); print("=" * 74)

# ---------------------------------------------------------------- load
batch = {}                      # sample_code -> (flowcell, lane)
for line in open(BATCH):
    acc, sm, fc, ln = line.rstrip("\n").split("\t")
    if sm:
        batch[sm] = (fc, ln)

meta = {}
with open(META) as fh:
    cols = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(cols)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < len(cols):
            continue
        meta[f[ix["sample_code"]]] = {
            "disease":    f[ix["disease_status_ena"]],
            "individual": f[ix["individual"]],
            "prep":       f[ix["wga_status_ena"]],
            "tissue":     f[ix["tissue_name"]],
            "location":   f[ix["location_name"]],
            "year":       f[ix["sampling_year"]],
        }

# microbiome readout: bacterial fraction of non-host reads
micro = {}
for p in glob.glob(os.path.join(RES, "05_kraken2", "*.kraken2.report")):
    s = os.path.basename(p)[: -len(".kraken2.report")]
    unc = root = bact = 0
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6:
            continue
        taxid, rank = f[4], f[3]
        if   taxid == "0": unc  = int(f[1])
        elif taxid == "1": root = int(f[1])
        elif taxid == "2" and rank == "D": bact = int(f[1])
    tot = unc + root
    if tot > 0:
        micro[s] = 100.0 * bact / tot

print(f"samples with batch info : {len(batch)}")
print(f"samples with metadata   : {len(meta)}")
print(f"samples with microbiome : {len(micro)}")

# ---------------------------------------------------------------- helpers
def cramers_v(table):
    chi2 = stats.chi2_contingency(table, correction=False)[0]
    n = table.sum()
    r, c = table.shape
    return np.sqrt(chi2 / (n * (min(r, c) - 1))) if n and min(r, c) > 1 else 0.0

def perm_assoc(labels, groups, nperm=NPERM):
    """Permutation test of association between a categorical label and a
    categorical batch. Chi-square is unusable here (sparse cells, many
    flowcells hold 1-2 samples), so the null is built by shuffling."""
    labs = np.array(labels); grps = np.array(groups)
    ul = {v: i for i, v in enumerate(np.unique(labs))}
    ug = {v: i for i, v in enumerate(np.unique(grps))}
    def tab(l):
        t = np.zeros((len(ul), len(ug)))
        for a, b in zip(l, grps):
            t[ul[a], ug[b]] += 1
        return t
    obs = cramers_v(tab(labs))
    shuffled = labs.copy()
    ge = 0
    for _ in range(nperm):
        RNG.shuffle(shuffled)
        if cramers_v(tab(shuffled)) >= obs:
            ge += 1
    return obs, (ge + 1) / (nperm + 1)

# ================================================================ LEG A
hdr("LEG A - is sequencing batch associated with disease status?")

codes = [s for s in batch if s in meta]
dis   = [meta[s]["disease"] for s in codes]
fc    = [batch[s][0] for s in codes]
fl    = [f"{batch[s][0]}.{batch[s][1]}" for s in codes]

print(f"\nsamples: {len(codes)}   flowcells: {len(set(fc))}   flowcell.lane: {len(set(fl))}")
print("\ndisease status:", dict(Counter(dis)))

# collapse to the contrast that matters: diseased-animal vs healthy
binary = ["tumour_animal" if d in ("tumor", "matched host") else "healthy"
          for d in dis]

for name, grp in (("flowcell", fc), ("flowcell.lane", fl)):
    v, p = perm_assoc(binary, grp)
    verdict = "ASSOCIATED" if p < 0.05 else "no evidence"
    print(f"\n  disease x {name:14s}  Cramer's V = {v:.3f}   p = {p:.4g}   -> {verdict}")

# how extreme is the imbalance in practice?
hdr("LEG A detail - batch composition")
by_fc = defaultdict(lambda: Counter())
for s in codes:
    by_fc[batch[s][0]][binary[codes.index(s)] if False else
                       ("tumour_animal" if meta[s]["disease"] in ("tumor", "matched host") else "healthy")] += 1
pure_t = [k for k, c in by_fc.items() if c["healthy"] == 0 and c["tumour_animal"] > 0]
pure_h = [k for k, c in by_fc.items() if c["tumour_animal"] == 0 and c["healthy"] > 0]
mixed  = [k for k, c in by_fc.items() if c["healthy"] > 0 and c["tumour_animal"] > 0]
print(f"\n  flowcells containing ONLY diseased-animal samples : {len(pure_t)}")
print(f"  flowcells containing ONLY healthy samples          : {len(pure_h)}")
print(f"  flowcells containing BOTH                          : {len(mixed)}")
sizes = sorted((sum(c.values()) for c in by_fc.values()))
print(f"  samples per flowcell: min {sizes[0]}, median {sizes[len(sizes)//2]}, max {sizes[-1]}")
big_pure = [(k, sum(by_fc[k].values())) for k in pure_t + pure_h if sum(by_fc[k].values()) >= 5]
if big_pure:
    print(f"\n  single-status flowcells holding >=5 samples ({len(big_pure)}):")
    for k, n in sorted(big_pure, key=lambda x: -x[1])[:12]:
        lab = "diseased-only" if k in pure_t else "healthy-only"
        print(f"    {k:14s} n={n:3d}  {lab}")

# ================================================================ LEG B
hdr("LEG B - does sequencing batch predict the microbiome readout?")

ok = [s for s in codes if s in micro]
vals = np.array([micro[s] for s in ok])
gfc  = np.array([batch[s][0] for s in ok])
print(f"\nsamples with both batch and microbiome: {len(ok)}")

groups = [vals[gfc == g] for g in np.unique(gfc) if (gfc == g).sum() >= 3]
if len(groups) >= 3:
    H, p = stats.kruskal(*groups)
    print(f"  Kruskal-Wallis across {len(groups)} flowcells (n>=3): H = {H:.1f}, p = {p:.3g}")
    print("  -> batch DOES predict the microbiome readout" if p < 0.05
          else "  -> no evidence batch predicts the microbiome readout")
    print("  (naive: batch is confounded with disease here, so this alone")
    print("   cannot separate technical batch from cancer biology)")

hdr("LEG B CLEAN - batch effect measured on HEALTHY samples only")
print("\nHealthy-only removes disease entirely. Anything left is technical.")
hs = [s for s in ok if meta[s]["disease"] == "healthy"]
hfcv = np.array([batch[s][0] for s in hs]); hv = np.array([micro[s] for s in hs])
big = [g for g in np.unique(hfcv) if (hfcv == g).sum() >= 5]
print(f"\n  healthy samples: {len(hs)}   flowcells with n>=5: {len(big)}")
if len(big) >= 3:
    H2, p2 = stats.kruskal(*[hv[hfcv == g] for g in big])
    print(f"  Kruskal-Wallis: H = {H2:.1f}, p = {p2:.3g}")
    print("  -> REAL TECHNICAL BATCH EFFECT (disease cannot explain it)" if p2 < 0.05
          else "  -> no batch effect once disease is removed")
    meds = sorted((float(np.median(hv[hfcv == g])), g, int((hfcv == g).sum())) for g in big)
    lo, hi = meds[0][0], meds[-1][0]
    print(f"\n  median bacterial % of non-host ranges {lo:.4f}% to {hi:.4f}%"
          f"  = {hi/lo:.1f}x across flowcells")
    print(f"  overall healthy median: {float(np.median(hv)):.4f}%")
    print(f"  lowest  flowcell: {meds[0][1]} (n={meds[0][2]}, {lo:.4f}%)")
    print(f"  highest flowcell: {meds[-1][1]} (n={meds[-1][2]}, {hi:.4f}%)")

hdr("Is flowcell merely a proxy for site / year / prep?")
for key, lab in (("location", "location"), ("year", "year"), ("prep", "prep")):
    t = defaultdict(set)
    for s in hs:
        t[batch[s][0]].add(meta[s][key])
    pure = sum(1 for g in big if len(t[g]) == 1)
    print(f"  flowcells (n>=5) holding a single {lab:9s}: {pure}/{len(big)}")

# ================================================================ PAIRED
hdr("THE ONE THAT MATTERS - are paired samples on the same batch?")

tum, hos = {}, {}
for s, m in meta.items():
    if s not in batch:
        continue
    k = m["individual"]
    if m["disease"] == "tumor":        tum[k] = s
    elif m["disease"] == "matched host": hos[k] = s

pairs = []
for k in tum:
    if k in hos:
        t, h = tum[k], hos[k]
        tp, hp = meta[t]["prep"], meta[h]["prep"]
        if tp == "native" and hp == "native":
            tier = 1 if meta[h]["tissue"] == "foot" else 2
        elif tp == "wga" and hp == "wga":
            tier = 3
        else:
            tier = 4
        pairs.append((tier, k, t, h))
pairs.sort()

print(f"\ntotal pairs with batch info: {len(pairs)}")
for lo, hi, lab in ((1, 2, "tiers 1-2 (MAIN ANALYSIS)"), (1, 4, "all tiers")):
    sub = [p for p in pairs if lo <= p[0] <= hi]
    same_fc = sum(1 for _, _, t, h in sub if batch[t][0] == batch[h][0])
    same_fl = sum(1 for _, _, t, h in sub if batch[t] == batch[h])
    print(f"\n  {lab}: n = {len(sub)}")
    print(f"    tumour & host on SAME flowcell      : {same_fc}/{len(sub)}")
    print(f"    tumour & host on SAME flowcell+lane : {same_fl}/{len(sub)}")

# do tumour and host occupy SEPARATE flowcell sets? (label-swap permutation)
for lab, sel in (("tiers 1-2", lambda q: q[0] <= 2), ("all tiers", lambda q: True)):
    sub = [q for q in pairs if sel(q)]
    if not sub:
        continue
    def shared(assign):
        a, b = Counter(), Counter()
        for (_, _, t, h), flip in zip(sub, assign):
            x, y = (h, t) if flip else (t, h)
            a[batch[x][0]] += 1; b[batch[y][0]] += 1
        return len(set(a) & set(b))
    obs = shared([0] * len(sub))
    null = [shared(RNG.integers(0, 2, len(sub))) for _ in range(NPERM)]
    pv = (sum(1 for v in null if v <= obs) + 1) / (NPERM + 1)
    print(f"\n  {lab}: flowcells serving BOTH roles = {obs} "
          f"(null median {int(np.median(null))}), p = {pv:.4g}")
    print("    -> tumour and host sit on SEPARATE flowcell sets" if pv < 0.05
          else "    -> no systematic tumour/host batch split")

print("\n  per-pair detail (tiers 1-2):")
print(f"    {'individual':<12} {'tumour fc.lane':<18} {'host fc.lane':<18} match")
for tier, k, t, h in [p for p in pairs if p[0] <= 2]:
    bt, bh = f"{batch[t][0]}.{batch[t][1]}", f"{batch[h][0]}.{batch[h][1]}"
    mark = "SAME" if bt == bh else ("same-fc" if batch[t][0] == batch[h][0] else "DIFFERENT")
    print(f"    {k:<12} {bt:<18} {bh:<18} {mark}")

# ================================================================ HOPPING
hdr("INDEX HOPPING EXPOSURE - lanes carrying both statuses")
by_lane = defaultdict(lambda: Counter())
for s in codes:
    st = "tumour_animal" if meta[s]["disease"] in ("tumor", "matched host") else "healthy"
    by_lane[f"{batch[s][0]}.{batch[s][1]}"][st] += 1
mixed_lanes = {k: c for k, c in by_lane.items() if c["healthy"] > 0 and c["tumour_animal"] > 0}
print(f"\n  lanes with both diseased and healthy samples: {len(mixed_lanes)} / {len(by_lane)}")
print("  (hopping can only move reads between samples sharing a lane;")
print("   a single-status lane cannot create a disease-correlated artefact)")
if mixed_lanes:
    print("\n  largest mixed lanes:")
    for k, c in sorted(mixed_lanes.items(), key=lambda x: -sum(x[1].values()))[:8]:
        print(f"    {k:16s} diseased={c['tumour_animal']:3d}  healthy={c['healthy']:3d}")
