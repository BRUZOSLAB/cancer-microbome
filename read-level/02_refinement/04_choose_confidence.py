#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04_choose_confidence.py
# Purpose: Compare Kraken 2 confidences 0, 0.05, 0.1 and 0.2 on the refined
#          reads: artifact genera should vanish, validated marine genera should
#          stay, and detection should depend little on depth.
# Inputs:
#          results/provenance/kraken2_confidence_sweep/conf_*/05_kraken2/*.kraken2.report.
# Outputs: <sweep folder>/confidence_choice/summary.tsv and markers.tsv (copies
#          in confidence_choice/).
# Run:     python read-level/02_refinement/04_choose_confidence.py "$RESULTS_DIR/provenance/kraken2_confidence_sweep"
# ------------------------------------------------------------------------------
"""Compare Kraken2 confidence levels on the refined reads and report which one to use.

For each confidence directory (results/provenance/kraken2_confidence_sweep/conf_<c>/05_kraken2) it reads the genus
clade counts straight from the Kraken2 reports (not Bracken) and reports, per
confidence:
  - artefact genera shown by atlas_validation to be adapter dimers or cockle DNA
    (should vanish),
  - validated marine genera (should survive),
  - total microbial genus reads and the depth dependence of genera per sample.

USE: 04_choose_confidence.py results/provenance/kraken2_confidence_sweep [<more folders holding conf_*> ...]
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

ARTEFACT = ["Xanthomonas", "Mycobacterium", "Buchnera", "Obesumbacterium", "Dyella",
            "Bordetella", "Bernardetia", "Chlorogloeopsis", "Pseudoxanthomonas"]
VALIDATED = ["Endozoicomonas", "Vibrio", "Polaribacter", "Tenacibaculum",
             "Pseudoalteromonas", "Shewanella"]
HOST_ARTEFACT = {"Homo"}


def genus_counts(report: Path) -> dict[str, int]:
    out = {}
    with report.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[3] == "G":
                out[f[5].strip()] = int(f[1])
    return out


def main(roots: list[Path]) -> None:
    confs = sorted({p.name for r in roots for p in r.glob("conf_*")}, key=lambda c: float(c[5:]))
    rows, depth_rows = [], []
    for c in confs:
        per = {}
        for r in roots:
            for rep in (r / c / "05_kraken2").glob("*.kraken2.report"):
                per[rep.name.split(".")[0]] = genus_counts(rep)
        df = pd.DataFrame(per).T.fillna(0)
        df = df.drop(columns=[g for g in HOST_ARTEFACT if g in df.columns])
        mic = df.sum(axis=1)
        ra = df.div(mic.where(mic > 0), axis=0).fillna(0)
        det = (df >= 10) & (ra >= 0.001)
        rho = spearmanr(det.sum(axis=1), mic).correlation
        depth_rows.append({"confidence": c[5:], "samples": len(df),
                           "median_microbial_genus_reads": int(mic.median()),
                           "median_genera_detected": int(det.sum(axis=1).median()),
                           "rho_genera_vs_depth": round(rho, 2)})
        for g in ARTEFACT + VALIDATED:
            reads = df[g] if g in df else pd.Series(0, index=df.index)
            rows.append({"confidence": c[5:], "genus": g,
                         "class": "artefact" if g in ARTEFACT else "validated",
                         "total_reads": int(reads.sum()),
                         "prevalence_pct": round(100 * (det[g].mean() if g in det else 0), 1),
                         "mean_rel_abund_pct": round(100 * (ra[g].mean() if g in ra else 0), 2)})
    summary = pd.DataFrame(depth_rows)
    markers = pd.DataFrame(rows)
    out = roots[0] / "confidence_choice"
    out.mkdir(exist_ok=True)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    markers.to_csv(out / "markers.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))
    print()
    print(markers.pivot_table(index=["class", "genus"], columns="confidence",
                              values="prevalence_pct").to_string())


if __name__ == "__main__":
    main([Path(p) for p in sys.argv[1:]])
