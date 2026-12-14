#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 05_collect_refine_stats.py
# Purpose: Combine the per-sample refine statistics into one table and report
#          how many read pairs each refinement step removed.
# Inputs:  $RESULTS_DIR/04_refined/<sample>.refine.stats.tsv (563 files,
#          written by 02_refine.sbatch).
# Outputs: refine_stats.tsv (one row per sample) and a cohort summary on
#          stdout.
# Run:     source read-level/config/paths.env && python read-level/02_refinement/05_collect_refine_stats.py [OUT.tsv]
# ------------------------------------------------------------------------------
"""Collect results/04_refined/*.refine.stats.tsv into one table."""
import csv
import os
import sys
from pathlib import Path

results = Path(os.environ.get("RESULTS_DIR",
                              os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/results"))
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("refine_stats.tsv")

rows = []
for f in sorted((results / "04_refined").glob("*.refine.stats.tsv")):
    with f.open() as fh:
        rows.extend(csv.DictReader(fh, delimiter="\t"))
if not rows:
    sys.exit(f"no *.refine.stats.tsv under {results / '04_refined'}")

cols = ["sample", "pairs_in", "pairs_after_fastp", "pairs_after_host_v2"]
for r in rows:
    a, b, c = (int(r[k]) for k in cols[1:])
    r["pct_removed_fastp"] = f"{100 * (a - b) / a:.2f}" if a else "NA"
    r["pct_removed_host_v2"] = f"{100 * (b - c) / b:.2f}" if b else "NA"
    r["pct_kept"] = f"{100 * c / a:.2f}" if a else "NA"
with out.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols + ["pct_removed_fastp", "pct_removed_host_v2", "pct_kept"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

tot = {k: sum(int(r[k]) for r in rows) for k in cols[1:]}
kept = sorted(float(r["pct_kept"]) for r in rows if r["pct_kept"] != "NA")
print(f"samples: {len(rows)}")
print(f"pairs in: {tot['pairs_in']:,}; after fastp: {tot['pairs_after_fastp']:,}; "
      f"after host_v2: {tot['pairs_after_host_v2']:,}")
print(f"cohort removed by fastp: {100 * (1 - tot['pairs_after_fastp'] / tot['pairs_in']):.1f}%; "
      f"by host_v2: {100 * (1 - tot['pairs_after_host_v2'] / tot['pairs_after_fastp']):.1f}%")
print(f"per-sample % kept: median {kept[len(kept) // 2]:.1f}, min {kept[0]:.1f}, max {kept[-1]:.1f}")
print(f"wrote {out}")
