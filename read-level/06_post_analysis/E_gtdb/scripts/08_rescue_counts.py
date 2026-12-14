#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 08_rescue_counts.py
# Purpose: per-sample genus counts with and without the GTDB rescue.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/08_rescue_counts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/08_rescue_counts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""08_rescue_counts.py - per-sample genus counts with and without the GTDB rescue.

Read precedence (pairs):
  std16  every pair keeps its Kraken2 standard-16 call (results/05_kraken2, conf 0.05)
  GTDB   a pair std16 left unclassified takes its GTDB R226 Kraken2 call (conf 0.05)
  Kaiju  a pair neither Kraken2 DB classified takes Kaiju's call, except in the 184
         host-noise genera (as atlas v5)

Genus keys follow the atlas: current NCBI genus taxid, Arcobacteraceae genera merged
into 2808963, Homo excluded. A GTDB genus is keyed by the NCBI genus that holds the
majority of its NCBI-labelled genomes (naming/gtdb_to_ncbi_genus.tsv); a GTDB genus
without NCBI-labelled genomes keeps its own key 'gtdb:<name>'.

Per sample, per key, columns:
  std16                 std16 genus clade reads (report)
  kaiju_extra           Kaiju credible genus reads on std16-unclassified pairs (= atlas v5)
  kaiju_noise           Kaiju reads of host-noise genera on those pairs (dropped, as v5)
  gtdb_rescue           GTDB genus reads on std16-unclassified pairs
  gtdb_rescue_new       ... of which Kaiju had no credible genus call (reads new beyond v5)
  gtdb_rescue_kaiju_same / _diff   ... Kaiju called the same / another credible genus
  kaiju_after_gtdb      Kaiju credible reads on pairs neither Kraken2 DB genus-resolved
Variants (genus-resolved denominators = column sums):
  V0  = std16                                  (Kraken2-only line, as atlas v4)
  V1  = std16 + gtdb_rescue                    (the T8 rescue)
  V5  = std16 + kaiju_extra                    (atlas v5 merged counts)
  V5G = std16 + gtdb_rescue + kaiju_after_gtdb (v5 with the rescue in front of Kaiju)
"""
import gzip
import os
import sys
from collections import Counter
from multiprocessing import Pool

import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
E = f"{ROOT}/analysis_20261016/E_gtdb"
V = f"{ROOT}/verification_v3"
KG = f"{E}/rescue/k2gtdb"
OUT = f"{E}/rescue/counts"
DB = f"{E}/db/k2_gtdb_r226_20250609"
ARCO = "2808963"
os.makedirs(OUT, exist_ok=True)

TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()
parent, rank = {}, {}
with open(f"{TAXDIR}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        parent[f[0]], rank[f[0]] = f[1], f[2]
merged = {}
with open(f"{TAXDIR}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[f[0]] = f[1].split("\t")[0]
hn = pd.read_csv(f"{V}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
NOISE = set(hn.loc[hn.kaiju_host_noise_call == "compatible_with_host_noise", "taxid"])

# GTDB Kraken2 taxonomy -> GTDB genus name (Arcobacteraceae family merged)
gpar, grank, gname = {}, {}, {}
with open(f"{DB}/ktaxonomy.tsv") as fh:
    for line in fh:
        f = [x.strip() for x in line.split("|")]
        gpar[f[0]], grank[f[0]], gname[f[0]] = f[1], f[2], f[4]
g2n = pd.read_csv(f"{E}/naming/gtdb_to_ncbi_genus.tsv", sep="\t", dtype=str).fillna("")
GKEY = {}
for gg, nt in zip(g2n.gtdb_genus, g2n.ncbi_genus_taxid):
    GKEY[gg] = nt if nt else f"gtdb:{gg}"
_gk = {}


def gtdb_key(t):
    if t in _gk:
        return _gk[t]
    x, key = t, None
    while x in gpar and x != "1":
        if grank[x] == "F" and gname[x] == "Arcobacteraceae":
            key = ARCO
            break
        if grank[x] == "G" and key is None:
            key = GKEY.get(gname[x], f"gtdb:{gname[x]}")
        x = gpar[x]
    _gk[t] = key
    return key


_nk = {}


def ncbi_key(t):
    """-> (genus key or None, is_microbial)"""
    if t in _nk:
        return _nk[t]
    x, lin = merged.get(t, t), []
    while x in parent:
        lin.append(x)
        if parent[x] == x:
            break
        x = parent[x]
    s = set(lin)
    micro = bool(s & {"2", "2157", "10239"})
    g = None
    if micro:
        g = ARCO if ARCO in s else next((y for y in lin if rank.get(y) == "genus"), None)
    _nk[t] = (g, micro)
    return _nk[t]


def std16_genus(path):
    """atlas convention: rank-G rows, Arcobacteraceae clade replaces its genera, Homo out"""
    c = Counter()
    inside, d0 = False, 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            nm = f[5]
            depth = len(nm) - len(nm.lstrip(" "))
            if inside and depth <= d0:
                inside = False
            tid, n = f[4], int(f[1])
            if tid == ARCO:
                inside, d0 = True, depth
                if n:
                    c[ARCO] += n
                continue
            if inside or f[3] != "G" or tid in ("9605", "9606") or n == 0:
                continue
            c[merged.get(tid, tid)] += n
    return c


def one(s):
    k2 = set()
    with gzip.open(f"{V}/kaiju_draw/{s}.k2calls.tsv.gz", "rt") as fh:
        for line in fh:
            k2.add(line.split("\t", 1)[0])
    kj = {}
    with gzip.open(f"{V}/kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            rid, t = line.rstrip("\n").split("\t")
            if rid not in k2:
                kj[rid] = t
    cols = ("kaiju_extra", "kaiju_noise", "gtdb_rescue", "gtdb_rescue_new", "gtdb_rescue_kaiju_same",
            "gtdb_rescue_kaiju_diff", "kaiju_after_gtdb")
    C = {c: Counter() for c in cols}
    n_gtdb_cls_unc, n_gtdb_cls_all, n_gtdb_genus_unc = 0, 0, 0
    gtdb_g = {}
    with gzip.open(f"{KG}/{s}.C.tsv.gz", "rt") as fh:
        for line in fh:
            rid, t = line.rstrip("\n").split("\t")
            n_gtdb_cls_all += 1
            if rid in k2:
                continue
            n_gtdb_cls_unc += 1
            g = gtdb_key(t)
            if g:
                gtdb_g[rid] = g
                n_gtdb_genus_unc += 1
    xt = Counter()   # (GTDB key, Kaiju credible key) on pairs both genus-resolved
    for rid, g in gtdb_g.items():
        C["gtdb_rescue"][g] += 1
        t = kj.get(rid)
        kg = None
        if t:
            kg_, _ = ncbi_key(t)
            kg = kg_ if kg_ and kg_ not in NOISE else None
        if kg is None:
            C["gtdb_rescue_new"][g] += 1
        elif kg == g:
            C["gtdb_rescue_kaiju_same"][g] += 1
        else:
            C["gtdb_rescue_kaiju_diff"][g] += 1
        if kg is not None:
            xt[(g, kg)] += 1
    for rid, t in kj.items():
        kg, _ = ncbi_key(t)
        if not kg:
            continue
        if kg in NOISE:
            C["kaiju_noise"][kg] += 1
            continue
        C["kaiju_extra"][kg] += 1
        if rid not in gtdb_g:
            C["kaiju_after_gtdb"][kg] += 1
    st = std16_genus(f"{ROOT}/results/05_kraken2/{s}.kraken2.report")
    keys = set(st) | set().union(*[set(c) for c in C.values()])
    rows = [(k, st.get(k, 0), *[C[c].get(k, 0) for c in cols]) for k in keys]
    df = pd.DataFrame(rows, columns=["key", "std16", *cols])
    df.insert(0, "sample_code", s)
    df.to_csv(f"{OUT}/{s}.tsv.gz", sep="\t", index=False)
    pd.DataFrame([(s, g, k, n) for (g, k), n in xt.items()], columns=["sample_code", "gtdb_key", "kaiju_key", "reads"]
                 ).to_csv(f"{OUT}/{s}.xtab.tsv.gz", sep="\t", index=False)
    return dict(sample_code=s, std16_classified=len(k2), gtdb_classified_all=n_gtdb_cls_all,
                gtdb_classified_on_std16_unclassified=n_gtdb_cls_unc,
                gtdb_genus_on_std16_unclassified=n_gtdb_genus_unc,
                kaiju_on_std16_unclassified=len(kj))


if __name__ == "__main__":
    samples = [x.strip() for x in open(f"{V}/units/samples.txt") if x.strip()]
    if os.environ.get("ONLY"):   # test one sample
        print(one(os.environ["ONLY"]))
        sys.exit(0)
    miss = [s for s in samples if not os.path.isfile(f"{KG}/{s}.done")]
    if miss:
        sys.exit(f"REFUSING: {len(miss)} samples without GTDB classification, e.g. {miss[:5]}")
    with Pool(int(os.environ.get("JOBS", "8"))) as p:
        res = p.map(one, samples, chunksize=1)
    pd.DataFrame(res).to_csv(f"{E}/rescue/rescue_per_sample.tsv", sep="\t", index=False)
    print("done", len(res))
