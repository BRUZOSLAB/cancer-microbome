#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 06c_msa_summary.py
# Purpose: the Renibacterium msa/p57 arithmetic, per sample.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/06c_msa_summary.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/06c_msa_summary.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""06c_msa_summary.py - the Renibacterium msa/p57 arithmetic, per sample.

Three expectations of msa reads if the organism were R. salmoninarum (msa present):
  E_plan    the study plan arithmetic: assigned pairs x 1,700 / 3,155,250 (one copy, pair as unit)
  E_plan2   the same with both msa copies of ATCC 33209 (x 2)
  E_map     nucleotide, from this sample's own coverage: mates aligned (qcov >= 0.8) to
            R. salmoninarum x (msa windows incl. read overhang) / genome length;
            compared with the observed mates in the msa loci and in 2-kb flanks on each side
  E_prot    protein (tblastn): the rate of reads hitting the 7 housekeeping controls per aa
            x msa length (558 aa) x 2 copies; observed = reads hitting any msa/p57 record
P(0) = exp(-E) (Poisson). the study plan's decisive threshold: E_plan >= 3 <=> assigned >= 5,568.
Output: tables/renibacterium_msa.tsv
"""
import sys
sys.dont_write_bytecode = True
import math
from pathlib import Path

import numpy as np
import pandas as pd

C = Path(__file__).resolve().parent.parent
G = 3155250
MSA = [("NC_010168.1", 111227, 112883), ("NC_010168.1", 945118, 946774)]   # verification_v2/panel/msa.bed (0-based start)
FL = 2000
q = pd.read_csv(C / "refs/msa_test/queries.tsv", sep="\t")
ctrl_aa = int(q[q.kind == "control"].length_aa.sum())
msa_aa = 558
rows = []
for d in sorted((C / "readlevel/Renibacterium").iterdir()) + [C / "readlevel/Leclercia/DNCE17_3657F"]:
    if not (d / "done").exists():
        continue
    cnt = pd.read_csv(d / "counts.tsv", sep="\t").iloc[0]
    assigned = int(cnt.report_clade_pairs)
    taken = int(cnt.pairs_taken)
    r = dict(set=d.parent.name, sample=d.name, assigned_pairs=assigned, pairs_taken=taken)
    r["E_plan"] = assigned * 1700 / G
    r["P0_plan"] = math.exp(-r["E_plan"])
    r["E_plan_2copies"] = 2 * r["E_plan"]
    r["P0_plan_2copies"] = math.exp(-r["E_plan_2copies"])
    a = pd.read_csv(d / "GCF_000018885.1.aln.tsv.gz", sep="\t", header=None,
                    names=["read", "mate", "contig", "pos", "rspan", "alc", "qlen", "qaln", "nm", "mapq"]) \
        if (d / "GCF_000018885.1.aln.tsv.gz").exists() and (d / "GCF_000018885.1.aln.tsv.gz").stat().st_size > 30 else pd.DataFrame(
        columns=["read", "mate", "contig", "pos", "rspan", "alc", "qlen", "qaln", "nm", "mapq"])
    a = a[(a.alc > 0) & (a.qaln / a.qlen >= 0.8)] if len(a) else a
    n_al = len(a)
    s0 = a.pos.to_numpy() - 1 if n_al else np.array([])
    e0 = s0 + (a.rspan.to_numpy() if n_al else 0)
    obs_in = obs_fl = 0
    win = fl_len = 0
    for c, s, e in MSA:
        obs_in += int(((s0 < e) & (e0 > s)).sum())
        obs_fl += int((((s0 < s) & (e0 > s - FL)) | ((s0 < e + FL) & (e0 > e))).sum())
        win += (e - s) + 150
        fl_len += 2 * FL + 150
    r.update(mates_aligned_Rsal=n_al, E_map=n_al * win / G, obs_msa_mates=obs_in,
             E_flanks=n_al * fl_len / G, obs_flank_mates=obs_fl)
    r["P0_map"] = math.exp(-r["E_map"])
    # protein level
    tb = d / "msa_tblastn.tsv"
    if tb.exists():
        b = pd.read_csv(tb, sep="\t", header=None,
                        names=["q", "s", "pident", "len", "evalue", "bits", "ss", "se"])
        nreads = int(open(d / "msa_tblastn.nreads").read().strip())
        ctrl_reads = b[b.q.str.startswith("ctrl_")].s.nunique()
        msa_hits = b[b.q.str.startswith("msa_")]
        r.update(tblastn_reads_searched=nreads, ctrl_reads_hit=ctrl_reads,
                 E_prot=ctrl_reads / ctrl_aa * msa_aa * 2, obs_msa_reads_prot=msa_hits.s.nunique(),
                 msa_hit_median_pident=float(msa_hits.pident.median()) if len(msa_hits) else np.nan,
                 ctrl_hit_median_pident=float(b[b.q.str.startswith("ctrl_")].pident.median())
                 if ctrl_reads else np.nan)
        r["P0_prot"] = math.exp(-r["E_prot"])
    rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(C / "tables/renibacterium_msa.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.to_string())
print("Plan threshold: assigned >= 3 * 3155250 / 1700 =", 3 * G / 1700)
