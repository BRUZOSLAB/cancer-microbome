#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# batch_sensitive_taxa.py
# Purpose: Per genus, healthy samples only: Kruskal-Wallis test of abundance
#          across flowcells (BH-corrected) and the flowcell fold range.
# Inputs:  $WORK_ROOT/microbiome_qc/batch.tsv; results/ (CaMi run 1).
# Outputs: batch_sensitive_taxa.tsv (argument 1).
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/01_batch_confounding/batch_sensitive_taxa.py batch_sensitive_taxa.tsv
# Note:    DATA, if set, overrides COCKLE_ROOT.
# ------------------------------------------------------------------------------
"""
batch_sensitive_taxa.py - flag genera whose abundance tracks sequencing batch.

Screened on HEALTHY SAMPLES ONLY. Disease never enters, so the resulting
blacklist is independent of the tumour-vs-host contrast and can be applied to
that test without circularity.

A genus that varies strongly across flowcells among healthy animals is being
driven by something technical. Because tumour and host samples sit on different
flowcells in 13 of 16 pairs, such a genus can produce a spurious tumour effect.

Output: batch_sensitive_taxa.tsv  (genus, KW H, p, q, flowcell fold-range, verdict)
"""
import os, glob, sys
from collections import defaultdict
import numpy as np
from scipy import stats

DATA = os.environ.get("DATA", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
OUT  = sys.argv[1] if len(sys.argv) > 1 else "batch_sensitive_taxa.tsv"
MIN_PREV, MIN_N = 0.5, 5

batch = {}
for line in open((os.environ.get("WORK_ROOT", "/mnt/slurm-406/ahakimzadeh") + "/microbiome_qc/batch.tsv")):
    acc, sm, fc, ln = line.rstrip("\n").split("\t")
    if sm:
        batch[sm] = fc

meta = {}
with open(os.path.join(DATA, "manifests", "ena_metadata.tsv")) as fh:
    cols = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(cols)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= len(cols):
            meta[f[ix["sample_code"]]] = f[ix["disease_status_ena"]]

# genus relative abundance per sample
abund, samples = defaultdict(dict), []
for p in sorted(glob.glob(os.path.join(DATA, "results", "06_bracken", "*.bracken.genus.tsv"))):
    s = os.path.basename(p)[: -len(".bracken.genus.tsv")]
    if meta.get(s) != "healthy" or s not in batch:
        continue
    rows, tot = {}, 0
    with open(p) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or f[0] == "Homo":
                continue
            n = float(f[5]); rows[f[0]] = n; tot += n
    if tot <= 0:
        continue
    samples.append(s)
    for g, n in rows.items():
        abund[g][s] = 100.0 * n / tot

print(f"healthy samples screened : {len(samples)}")
fc = {s: batch[s] for s in samples}
big = [g for g, c in
       ((g, sum(1 for s in samples if fc[s] == g)) for g in set(fc.values())) if c >= MIN_N]
print(f"flowcells with n>={MIN_N}   : {len(big)}")

res = []
for g, d in abund.items():
    prev = sum(1 for s in samples if d.get(s, 0) > 0) / len(samples)
    if prev < MIN_PREV:
        continue
    groups = [np.array([d.get(s, 0.0) for s in samples if fc[s] == f]) for f in big]
    groups = [x for x in groups if len(x) >= MIN_N]
    if len(groups) < 3:
        continue
    try:
        H, p = stats.kruskal(*groups)
    except ValueError:
        continue
    meds = [float(np.median(x)) for x in groups]
    lo = min(m for m in meds if m > 0) if any(m > 0 for m in meds) else 0.0
    hi = max(meds)
    res.append((g, H, p, (hi / lo if lo > 0 else float("inf")), prev))

res.sort(key=lambda r: r[2])
m = len(res)
with open(OUT, "w") as fh:
    fh.write("genus\tkruskal_H\tp\tq_bh\tflowcell_fold_range\tprevalence\tverdict\n")
    flagged = 0
    for i, (g, H, p, fold, prev) in enumerate(res, 1):
        q = min(1.0, p * m / i)
        bad = q < 0.05
        flagged += bad
        fh.write(f"{g}\t{H:.2f}\t{p:.3g}\t{q:.3g}\t{fold:.1f}\t{prev:.2f}\t"
                 f"{'BATCH-SENSITIVE' if bad else 'ok'}\n")

print(f"\ngenera tested (prevalence >= {MIN_PREV:.0%}) : {m}")
print(f"BATCH-SENSITIVE at BH q<0.05          : {flagged}  ({100*flagged/m:.0f}%)")
print(f"usable for the disease contrast        : {m - flagged}")
print(f"\nwritten: {OUT}")
print("\nmost batch-driven genera:")
print(f"  {'genus':<26}{'p':>10}{'fold range':>12}")
for g, H, p, fold, prev in res[:12]:
    print(f"  {g:<26}{p:>10.2e}{fold:>11.1f}x")
