#!/usr/bin/env python
# ------------------------------------------------------------------------------
# stress_b.py
# Purpose: bin the Kraken-free assembly with no Kraken label and no reference:
#          contigs >= 2.5 kb clustered on log depth across the six samples plus
#          GC. The reference and the old bin are used only afterwards, to read
#          the result.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python mags/stress_test/stress_b.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/mags/stress_test/stress_b.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""stress_b.py WORK OUT SAMPLES... - bin the Kraken-free assembly with no Kraken label and no reference:
contigs >= 2.5 kb clustered on log depth across the six samples plus GC. The reference and the old
bin are used only afterwards, to read the result.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd

W, O, S = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]


def dbscan(F, eps, min_samples):
    """Density clusters (numpy only): core points have >= min_samples neighbours within eps, a cluster
    grows outward from core points, everything left over is -1."""
    n, e2 = len(F), eps * eps
    F = F.astype(np.float32)
    core = np.zeros(n, bool)
    for i in range(0, n, 500):
        d = ((F[i:i + 500, None, :] - F[None, :, :]) ** 2).sum(2)
        core[i:i + 500] = (d <= e2).sum(1) >= min_samples
    lab = np.full(n, -1)
    k = 0
    for s in np.flatnonzero(core):
        if lab[s] >= 0:
            continue
        lab[s] = k
        stack = [s]
        while stack:
            i = stack.pop()
            idx = np.flatnonzero(lab < 0)
            near = idx[((F[idx] - F[i]) ** 2).sum(1) <= e2]
            lab[near] = k
            stack.extend(near[core[near]].tolist())
        k += 1
    return lab


seqs, name = {}, None
for l in open(W / "asm/final.contigs.fa"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
c = pd.DataFrame({"contig": list(seqs), "length": [len(v) for v in seqs.values()],
                  "gc": [(v.count("G") + v.count("C")) / max(len(v), 1) for v in seqs.values()]}).set_index("contig")
for s in S:
    x = pd.read_csv(W / f"{s}.counts", sep="\t", header=None, names=["contig", "n"]).set_index("contig").n
    c[s] = x.reindex(c.index).fillna(0) * 150 / c.length
def afid(paf, key):
    p = pd.read_csv(paf, sep="\t", header=None, usecols=range(12),
                    names=["q", "ql", "qs", "qe", "st", "t", "tl", "ts", "te", "m", "bl", "mq"])
    return p
o = afid(W / "oldbin_vs_full.paf", "q")
cov = 0
for q, x in o.groupby("q"):
    v = np.zeros(int(x.ql.iloc[0]), bool)
    for a, b in zip(x.qs, x.qe):
        v[a:b] = True
    cov += v.sum()
bin_len = sum(x.ql.iloc[0] for _, x in o.groupby("q"))
print(f"full assembly: {len(c)} contigs, {c.length.sum():,} bp, N contigs >= 2.5 kb {(c.length >= 2500).sum()}")
print(f"old bin reproduced in Kraken-free assembly: {cov:,} bp aligned; identity {o.m.sum() / o.bl.sum():.4f}; old bin contigs with a hit {o.q.nunique()}")
r = afid(W / "full_vs_ref.paf", "q")
print(f"Kraken-free assembly aligned to R. salmoninarum: {(r.qe - r.qs).sum():,} bp in {r.q.nunique()} contigs, identity {r.m.sum() / r.bl.sum():.4f}")
d = c[c.length >= 2500].copy()
Z = np.log2(d[S].to_numpy() + 0.25)
F = np.c_[Z, 8 * d.gc.to_numpy()]
best = None
for eps in (0.8, 1.2, 1.6, 2.0):
    lab = dbscan(F, eps, 5)
    d["cl"] = lab
    sz = d[d.cl >= 0].groupby("cl").length.sum().sort_values(ascending=False)
    print(f"eps {eps}: clusters {sz.size}; top sizes {[int(v) for v in sz.head(5)]}; noise bp {int(d.length[d.cl < 0].sum())}")
    if eps == 1.2:
        best = d.cl.copy()
d["cl"] = best
hit = set(r.q[r.qe - r.qs >= 500])
sz = d[d.cl >= 0].groupby("cl").length.sum().sort_values(ascending=False)
for i, k in enumerate(sz.index[:4]):
    x = d[d.cl == k]
    print(f"cluster {k}: {x.length.sum():,} bp, {len(x)} contigs, GC {np.average(x.gc, weights=x.length):.3f}, "
          f"share of contigs with reference hit {x.index.isin(hit).mean():.2f}, median depths {np.round(x[S].median().to_numpy(), 2)}")
    with open(O / f"unbiased_cluster_{i}.fa", "w") as fh:
        for n in x.index:
            fh.write(f">{n}\n{seqs[n]}\n")
c.to_csv(W / "full_contigs.tsv", sep="\t")
