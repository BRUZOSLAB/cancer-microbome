#!/usr/bin/env python
# ------------------------------------------------------------------------------
# stress_a.py
# Purpose: independent purity checks of one read-label bin. Per contig:
#          alignment to the reference (PAF), GC, canonical 4-mer composition
#          (robust distance in PCA space), sample-of-origin profile of the
#          mapped mates (robust Aitchison distance). None of the composition or
#          profile tests uses Kraken labels or the reference.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python mags/stress_test/stress_a.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/mags/stress_test/stress_a.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""stress_a.py GROUPDIR PAF OUT - independent purity checks of one read-label bin.
Per contig: alignment to the reference (PAF), GC, canonical 4-mer composition (robust distance in
PCA space), sample-of-origin profile of the mapped mates (robust Aitchison distance). None of the
composition or profile tests uses Kraken labels or the reference.
"""
import itertools
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd

D, paf, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
c = pd.read_csv(D / "contigs.tsv", sep="\t")
seqs, name = {}, None
for l in open(D / "asm/final.contigs.fa"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}

# reference alignment
p = pd.read_csv(paf, sep="\t", header=None, usecols=range(12),
                names=["q", "ql", "qs", "qe", "st", "t", "tl", "ts", "te", "m", "bl", "mq"])
rows = []
for q, x in p.groupby("q"):
    cov = np.zeros(int(x.ql.iloc[0]), bool)
    for s, e in zip(x.qs, x.qe):
        cov[s:e] = True
    rows.append((q, cov.mean(), x.m.sum() / x.bl.sum()))
a = pd.DataFrame(rows, columns=["contig", "ref_af", "ref_id"])
c = c.merge(a, on="contig", how="left").fillna({"ref_af": 0.0})

# canonical tetranucleotide CLR
kmers = ["".join(k) for k in itertools.product("ACGT", repeat=4)]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
canon = sorted({min(k, rc(k)) for k in kmers})
ix = {k: canon.index(min(k, rc(k))) for k in kmers}
def tnf(s):
    v = np.ones(len(canon))
    for i in range(len(s) - 3):
        j = ix.get(s[i:i + 4])
        if j is not None:
            v[j] += 1
    v = np.log(v / v.sum())
    return v - v.mean()
b = c[c.in_bin & (c.length >= 2500)].copy()
X = np.array([tnf(seqs[k]) for k in b.contig])
w = b.length.to_numpy(float)
mu = np.median(X, axis=0)
U, S, Vt = np.linalg.svd(X - mu, full_matrices=False)
P = (X - mu) @ Vt[:5].T
dist = np.sqrt(((P - np.median(P, axis=0)) ** 2).sum(1))
b["tnf_d"] = dist
mad = np.median(np.abs(dist - np.median(dist)))
b["tnf_out"] = dist > np.median(dist) + 4 * 1.4826 * mad

# sample profile of mapped mates
m = pd.read_csv(D / "map.tsv", sep="\t", header=None, names=["read", "contig"])
m["run"] = m.read.str.split(".").str[0]
t = m[m.contig.isin(b.contig)].groupby(["contig", "run"]).size().unstack(fill_value=0)
runs = list(t.columns)
if len(runs) > 1:
    L = np.log(t.to_numpy(float) + 1)
    L = L - L.mean(1, keepdims=True)
    med = np.median(L, axis=0)
    d = np.sqrt(((L - med) ** 2).sum(1))
    r = pd.DataFrame({"contig": t.index, "prof_d": d})
    b = b.merge(r, on="contig", how="left")
    mad = np.median(np.abs(d - np.median(d)))
    b["prof_out"] = b.prof_d > np.median(d) + 4 * 1.4826 * mad
else:
    b["prof_d"] = np.nan; b["prof_out"] = False
c = c.merge(b[["contig", "tnf_d", "tnf_out", "prof_d", "prof_out"]], on="contig", how="left")
c.to_csv(out / f"{D.name}.contigs.tsv", sep="\t", index=False)

inb = c[c.in_bin]
L = inb.length.sum()
def share(mask):
    return float(inb.length[mask].sum() / L)
print(f"== {D.name}: bin {L:,} bp, {len(inb)} contigs; {b.length.sum():,} bp in contigs >= 2.5 kb")
print(f"aligned to reference, length-weighted AF {float((inb.ref_af * inb.length).sum() / L):.3f}")
aln = inb[inb.ref_af > 0]
print("identity quantiles over aligned contigs, length-weighted:",
      np.round(np.quantile(np.repeat(aln.ref_id.to_numpy(), (aln.length / 200).astype(int)), [.05, .25, .5, .75, .95]), 4))
for lo, hi in [(0, .001), (.001, .5), (.5, .9), (.9, 1.01)]:
    print(f"  contigs with ref AF in [{lo},{hi}): {share((inb.ref_af >= lo) & (inb.ref_af < hi)):.3f} of bin bp")
print(f"GC quantiles (length-weighted): ", np.round(np.quantile(np.repeat(inb.gc.to_numpy(), (inb.length / 200).astype(int)), [.01, .05, .5, .95, .99]), 3))
print(f"TNF outliers: {share(inb.tnf_out.fillna(False).astype(bool)):.3f} of bin bp")
print(f"sample-profile outliers: {share(inb.prof_out.fillna(False).astype(bool)):.3f} of bin bp")
both = inb.tnf_out.fillna(False).astype(bool) & (inb.ref_af < 0.5)
print(f"TNF outlier AND ref AF < 0.5: {share(both):.3f} of bin bp ({int(both.sum())} contigs)")
rej = c[~c.in_bin & (c.ref_af >= 0.5)]
print(f"NOT in bin but >= 50% aligned to reference: {rej.length.sum():,} bp in {len(rej)} contigs (median t_share {rej.t_share.median()}, median T {rej['T'].median()})")
pick = inb[inb.ref_af < 0.5].sort_values("length", ascending=False).head(40).contig.tolist()
ok = inb[inb.ref_af >= 0.9].sort_values("length", ascending=False).head(10).contig.tolist()
top = inb.sort_values("length", ascending=False).head(30).contig.tolist()
(out / f"{D.name}.low_af.ids").write_text("\n".join(pick) + "\n")
(out / f"{D.name}.high_af.ids").write_text("\n".join(ok) + "\n")
(out / f"{D.name}.longest.ids").write_text("\n".join(top) + "\n")
