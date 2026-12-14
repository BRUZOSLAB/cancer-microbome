#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_sample_denominators.py
# Purpose: per-sample host burden and atlas denominators, all 563 samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && python scripts/02_sample_denominators.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/02_sample_denominators.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""02_sample_denominators.py — per-sample host burden and atlas denominators, all 563 samples.

Per sample (results/09_tables/sample_metadata.tsv, analysed == true):
  pairs_after_fastp, pairs_after_host_v2   results/04_refined/<S>.refine.stats.tsv
  host_v2_removed  = pairs_after_fastp - pairs_after_host_v2 (cockle reads the V1.2
                     screen let through and host_v2 caught; the escaped set came from these)
  N_kraken_c0.05   genus-resolved Kraken2 reads (atlas rule) from results/05_kraken2
  N_kraken_c0.1    same, results/provenance/kraken2_confidence_sweep/conf_0.1
  homo_c0.05       Kraken2 Homo clade reads (host fallback to the only eukaryote in std16)
  N_kaiju          Kaiju genus-resolved microbial reads (Kaiju's own denominator)
  N_extra          Kaiju extra genus reads (Kraken2-unclassified reads), host-noise genera removed
  N_merged         N_kraken_c0.05 + N_extra (atlas v5 merged denominator)
Output: tables/sample_denominators.tsv
"""
import gzip
import os
import sys
from collections import Counter
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

import pandas as pd  # noqa: E402

R = C.ROOT
TX = C.taxonomy()
KEY = C.kaiju_key_fn(TX)
noise = pd.read_csv(f"{C.V3}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
NOISY = set(noise[noise.kaiju_host_noise_call == "compatible_with_host_noise"].taxid)


def homo(report):
    with open(report) as fh:
        for line in fh:
            f = line.split("\t")
            if f[4] == "9605":
                return int(f[1])
    return 0


def one(s):
    st = open(f"{R}/results/04_refined/{s}.refine.stats.tsv").read().split("\n")[1].split("\t")
    rep = f"{R}/results/05_kraken2/{s}.kraken2.report"
    rep1 = f"{R}/results/provenance/kraken2_confidence_sweep/conf_0.1/05_kraken2/{s}.kraken2.report"
    nk = sum(C.kraken_report_genus(rep).values())
    nk1 = sum(C.kraken_report_genus(rep1).values()) if os.path.isfile(rep1) else None
    kj = Counter()
    with gzip.open(f"{C.V3}/kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            kj[line.rstrip("\n").split("\t")[1]] += 1
    n_kaiju = sum(n for t, n in kj.items() if KEY(t)[0])
    return dict(sample_code=s, pairs_in=int(st[1]), pairs_after_fastp=int(st[2]),
                pairs_after_host_v2=int(st[3]), host_v2_removed=int(st[2]) - int(st[3]),
                N_kraken_c005=nk, N_kraken_c01=nk1, homo_c005=homo(rep), N_kaiju=n_kaiju)


if __name__ == "__main__":
    md = pd.read_csv(f"{R}/results/09_tables/sample_metadata.tsv", sep="\t")
    md = md[md.analysed.astype(str).str.lower() == "true"]
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as p:
        rows = p.map(one, list(md.sample_code), chunksize=4)
    d = pd.DataFrame(rows)
    # Kaiju extra genus reads (non-noise) per sample, from the project table
    ex = pd.read_csv(f"{C.V3}/units/kaiju_extra_counts.tsv", sep="\t", dtype={"taxid": str})
    ex["g"] = [KEY(t)[0] for t in ex.taxid]
    ex = ex[ex.g.notna() & ~ex.g.isin(NOISY)]
    d["N_extra"] = d.sample_code.map(ex.groupby("sample").reads.sum()).fillna(0).astype(int)
    d["N_merged"] = d.N_kraken_c005 + d.N_extra
    d = md[["sample_code", "disease_status", "tissue_name", "dna_prep", "country_name"]].merge(d, on="sample_code")
    os.makedirs(f"{C.B}/tables", exist_ok=True)
    d.to_csv(f"{C.B}/tables/sample_denominators.tsv", sep="\t", index=False)
    # check against the atlas's own samples.tsv
    at = pd.read_csv(f"{R}/atlas/tables/samples.tsv", sep="\t")
    m = at.merge(d, on="sample_code")
    print("atlas samples matched:", len(m), "of", len(at))
    print("genus_microbial_reads == N_kraken_c005:", (m.genus_microbial_reads == m.N_kraken_c005).sum())
    print("genus_microbial_reads_merged == N_merged:", (m.genus_microbial_reads_merged == m.N_merged).sum())
    print("nonhost_pairs == pairs_after_host_v2:", (m.nonhost_pairs == m.pairs_after_host_v2).sum())
    print(d.describe().T.to_string())
