#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 08_t5_figures.py
# Purpose: identity distributions and coverage tracks for T5 + positive
#          control.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/08_t5_figures.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/08_t5_figures.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""08_t5_figures.py - identity distributions and coverage tracks for T5 + positive control.

Row 1: per-mate identity (qcov >= 0.8) pooled over the selected samples: claimed genome,
       best congener (if any) and best other-genus neighbour (by mates aligned).
Row 2: depth along the claimed genome (10-kb bins, normalised to the mean) for the sample
       with most reads; rRNA operons marked.
Output: figures/t5_identity_coverage.png, tables/t5_identity_pooled.tsv
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
C = HERE.parent
refs = pd.read_csv(C / "refs/references.tsv", sep="\t")
gen = pd.read_csv(C / "tables/readlevel_genomes.tsv", sep="\t")
tasks = pd.read_csv(C / "work/tasks.tsv", sep="\t")
cols = ["read", "mate", "contig", "pos", "rspan", "alc", "qlen", "qaln", "nm", "mapq"]


def load(set_, smp, acc):
    p = C / f"readlevel/{set_}/{smp}/{acc}.aln.tsv.gz"
    if not p.exists() or p.stat().st_size < 30:
        return pd.DataFrame(columns=cols + ["identity"])
    a = pd.read_csv(p, sep="\t", header=None, names=cols)
    a = a[(a.alc > 0) & (a.qaln / a.qlen >= 0.8)].copy()
    a["identity"] = (a.alc - a.nm) / a.alc
    return a


sets = ["Renibacterium", "Leclercia", "Endozoicomonas"]
fig, axes = plt.subplots(2, 3, figsize=(13, 6.5))
pooled = []
for j, st in enumerate(sets):
    R = refs[refs.set == st].drop_duplicates("accession")
    claimed = R[R.role == "claimed"].iloc[0]
    g = gen[gen.set == st].groupby(["accession", "organism", "role", "genus"]).mates_aligned.sum().reset_index()
    cg = claimed.organism.split()[0]
    cong = g[(g.genus == cg) & (g.accession != claimed.accession)].sort_values("mates_aligned").tail(1)
    nb = g[g.genus != cg].sort_values("mates_aligned").tail(1)
    show = [(claimed.accession, claimed.organism, "#2a78d6")]
    if len(cong):
        show.append((cong.iloc[0].accession, cong.iloc[0].organism, "#1baf7a"))
    if len(nb):
        show.append((nb.iloc[0].accession, nb.iloc[0].organism, "#eb6834"))
    ax = axes[0, j]
    smps = tasks[tasks.set == st]["sample"]
    tot_mates = int(gen[(gen.set == st)].drop_duplicates("sample").n_mates.sum())
    for acc, org, col in show:
        idt = np.concatenate([load(st, s_, acc).identity.to_numpy() for s_ in smps])
        pooled.append(dict(set=st, accession=acc, organism=org, mates_aligned=len(idt), mates_total=tot_mates,
                           frac_aligned=len(idt) / tot_mates if tot_mates else np.nan,
                           median_identity=np.median(idt) if len(idt) else np.nan,
                           frac_ge97=(idt >= 0.97).mean() if len(idt) else np.nan))
        if len(idt):
            ax.hist(idt * 100, bins=np.arange(80, 100.6, 0.67), histtype="step", lw=1.4, color=col,
                    label=f"{org[:32]} (n={len(idt):,}; {len(idt) / tot_mates:.0%} aligned)", density=False)
    ax.set_yscale("log"); ax.set_xlabel("identity of aligned mates (%)", fontsize=8)
    ax.set_title(f"{st}: {tot_mates:,} mates from {len(smps)} samples", fontsize=9)
    ax.legend(fontsize=6, frameon=False, loc="upper left")
    # coverage track
    top = tasks[tasks.set == st].sort_values("kraken_reads").iloc[-1]["sample"]
    a = load(st, top, claimed.accession)
    L = {}
    name = None
    for line in open(C / f"refs/genomes/{claimed.accession}/genome.fna"):
        if line.startswith(">"):
            name = line[1:].split()[0]; L[name] = 0
        else:
            L[name] += len(line.strip())
    off, o = {}, 0
    for k, v in L.items():
        off[k] = o; o += v
    pos = np.array([off.get(c, 0) for c in a.contig]) + a.pos.to_numpy()
    b = np.bincount(pos // 10000, minlength=o // 10000 + 1).astype(float)
    ax = axes[1, j]
    ax.plot(np.arange(len(b)) * 10, b / b.mean() if b.mean() else b, lw=0.6, color="#2a78d6")
    gff = pd.read_csv(C / f"refs/genomes/{claimed.accession}/genome.gff", sep="\t", comment="#", header=None)
    rr = gff[gff[2] == "rRNA"]
    for c, s_ in zip(rr[0], rr[3]):
        ax.axvline((off.get(c, 0) + s_) / 1000, color="#eb6834", lw=0.5, alpha=0.6)
    ax.set_title(f"{top}: depth on {claimed.organism[:30]} (10-kb bins / mean; orange = rRNA)", fontsize=8)
    ax.set_xlabel("genome position (kb, contigs concatenated)", fontsize=8)
fig.tight_layout()
fig.savefig(C / "figures/t5_identity_coverage.png", dpi=200)
pd.DataFrame(pooled).to_csv(C / "tables/t5_identity_pooled.tsv", sep="\t", index=False)
print(pd.DataFrame(pooled).to_string())
