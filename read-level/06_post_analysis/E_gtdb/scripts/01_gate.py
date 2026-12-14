#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01_gate.py
# Purpose: T8(a): how many microbial reads does Kraken2 standard-16 (conf 0.05)
#          leave unclassified, and how much of that is microbial rather than
#          residual host?
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/01_gate.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/01_gate.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""01_gate.py - T8(a): how many microbial reads does Kraken2 standard-16 (conf 0.05)
leave unclassified, and how much of that is microbial rather than residual host?

Read-only inputs (ROOT = project root):
  results/04_dedup/<S>.dedup.json          pairs after run-1 host+human removal and dedup
  results/04_refined/<S>.refine.stats.tsv  pairs after re-trim and the second host screen
                                           (= the Kraken2 input)
  results/05_kraken2/<S>.kraken2.report    Kraken2 std16, conf 0.05 (atlas confidence)
  verification_v3/units/kaiju_extra_counts.tsv
                                           Kaiju calls on the pairs Kraken2 left
                                           unclassified (per-read merge, 01c_kaiju_extra.py)
  verification_v3/noise_kaiju/escaped.kaiju.C.tsv.gz
                                           Kaiju calls on 2.2 M pure-cockle escaped reads
  verification_v3/tables/kaiju_genera_vs_host_noise.tsv
                                           per-genus host-noise call (184 genera compatible)
  verification_v3/taxonomy/taxdump_20260928 shared NCBI taxonomy
  results/09_tables/sample_metadata.tsv    groups

Scope: GTDB covers Bacteria and Archaea only, so the gate is computed on Bacteria+Archaea
(BA). Viruses are reported in separate columns.

Per sample (all counts are read pairs):
  K_BA        Kraken2 clade reads of Bacteria (2) + Archaea (2157)
  K_BA_genus  of those, genus-resolved (sum of rank-G rows; Arcobacteraceae family
              counted once, as in the atlas)
  U           Kraken2 unclassified
  J_BA        Kaiju BA calls among U                         (upper bound of rescuable)
  J_BA_noise_floor = floor_BA x U, floor_BA = Kaiju BA call rate on escaped cockle reads
              (worst case: every unclassified read is host)
  J_BA_net    max(0, J_BA - J_BA_noise_floor)                (sample-wide noise-subtracted)
  J_BA_genus_credible  Kaiju BA genus-resolved calls among U in genera NOT
              'compatible_with_host_noise' (the atlas v5 rule)  (central estimate)
Fractions (unclassified microbial fraction, UMF):
  UMF_upper   = J_BA / (K_BA + J_BA)
  UMF_net     = J_BA_net / (K_BA + J_BA_net)
  UMF_genus   = J_BA_genus_credible / (K_BA_genus + J_BA_genus_credible)   <- gate value
Residual host share of U is reported as 1 - (J_BA + J_V)/U  (lower bound on non-microbial).
"""
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
V = f"{ROOT}/verification_v3"
OUT = f"{ROOT}/analysis_20261016/E_gtdb/gate"
os.makedirs(OUT, exist_ok=True)
ARCO = "2808963"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()

# ---- taxonomy -------------------------------------------------------------
parent, rank = {}, {}
with open(f"{TAXDIR}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        parent[f[0]] = f[1]
        rank[f[0]] = f[2]
merged = {}
with open(f"{TAXDIR}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[f[0]] = f[1].split("\t")[0]
_cache = {}


def classify(t):
    """-> (domain_group, genus_or_None). domain_group in BA, V, EUK, OTHER, NA."""
    if t in _cache:
        return _cache[t]
    t0 = t
    t = merged.get(t, t)
    if t not in parent:
        _cache[t0] = ("NA", None)
        return _cache[t0]
    lin, x = [], t
    while True:
        lin.append(x)
        p = parent.get(x)
        if p is None or p == x:
            break
        x = p
    s = set(lin)
    if "2" in s or "2157" in s:
        dom = "BA"
    elif "10239" in s:
        dom = "V"
    elif "2759" in s:
        dom = "EUK"
    else:
        dom = "OTHER"
    g = None
    if dom in ("BA", "V"):
        if ARCO in s:
            g = ARCO
        else:
            for y in lin:
                if rank.get(y) == "genus":
                    g = y
                    break
    _cache[t0] = (dom, g)
    return _cache[t0]


# ---- Kaiju floor on pure cockle (escaped) -----------------------------------
esc_pairs = int(open(f"{V}/noise_kaiju/escaped.counts.tsv").read().split("\n")[1].split("\t")[1])
esc = Counter()
with gzip.open(f"{V}/noise_kaiju/escaped.kaiju.C.tsv.gz", "rt") as fh:
    for line in fh:
        t = line.rstrip("\n").split("\t")[1]
        d, g = classify(t)
        esc[d] += 1
        if d == "BA" and g:
            esc["BA_genus"] += 1
floor_BA = esc["BA"] / esc_pairs
floor_V = esc["V"] / esc_pairs

hn = pd.read_csv(f"{V}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
noise_genera = set(hn.loc[hn.kaiju_host_noise_call == "compatible_with_host_noise", "taxid"])
esc_credible = 0
with gzip.open(f"{V}/noise_kaiju/escaped.kaiju.C.tsv.gz", "rt") as fh:
    for line in fh:
        d, g = classify(line.rstrip("\n").split("\t")[1])
        if d == "BA" and g and g not in noise_genera:
            esc_credible += 1
floor_BA_credible = esc_credible / esc_pairs

# ---- Kaiju extra reads (on Kraken2-unclassified pairs) -----------------------
J = defaultdict(Counter)
with open(f"{V}/units/kaiju_extra_counts.tsv") as fh:
    next(fh)
    for line in fh:
        s, t, n = line.rstrip("\n").split("\t")
        n = int(n)
        d, g = classify(t)
        J[s]["J_" + d] += n
        if d == "BA" and g:
            J[s]["J_BA_genus"] += n
            if g in noise_genera:
                J[s]["J_BA_genus_hostnoise"] += n
            else:
                J[s]["J_BA_genus_credible"] += n
        if d == "V" and g:
            J[s]["J_V_genus"] += n


# ---- Kraken2 reports ----------------------------------------------------------
def kraken(path):
    out = Counter()
    dom, ddepth, in_arco, adepth = None, -1, False, -1
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            depth = len(name) - len(name.lstrip(" "))
            rk, tid, n = f[3], f[4], int(f[1])
            if tid == "0":
                out["U"] = n
                continue
            if tid == "1":
                out["K_classified"] = n
            if dom and depth <= ddepth:
                dom = None
            if in_arco and depth <= adepth:
                in_arco = False
            if tid in ("2", "2157"):
                dom, ddepth = "BA", depth
                out["K_BA"] += n
            elif tid == "10239":
                dom, ddepth = "V", depth
                out["K_V"] += n
            elif tid == "9606":
                out["K_human"] += n
            if tid == ARCO and dom == "BA":
                in_arco, adepth = True, depth
                out["K_BA_genus"] += n
                continue
            if rk == "G" and dom and not in_arco and tid not in ("9605", "9606"):
                out[f"K_{dom}_genus"] += n
    return out


meta = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t", dtype=str)
rows = []
for s in meta.sample_code:
    k = kraken(f"{ROOT}/results/05_kraken2/{s}.kraken2.report")
    dd = json.load(open(f"{ROOT}/results/04_dedup/{s}.dedup.json"))
    D = dd["summary"]["after_filtering"]["total_reads"] // 2
    with open(f"{ROOT}/results/04_refined/{s}.refine.stats.tsv") as fh:
        f = fh.read().split("\n")[1].split("\t")
    R = int(f[3])
    r = dict(sample_code=s, dedup_pairs=D, refined_pairs=R, host_v2_or_qc_removed=D - R)
    r.update({c: k.get(c, 0) for c in ("K_classified", "U", "K_BA", "K_BA_genus", "K_V", "K_V_genus", "K_human")})
    r.update({c: J[s].get(c, 0) for c in ("J_BA", "J_BA_genus", "J_BA_genus_credible", "J_BA_genus_hostnoise",
                                          "J_V", "J_V_genus", "J_EUK", "J_OTHER", "J_NA")})
    rows.append(r)
df = pd.DataFrame(rows)
assert (df.K_classified + df.U == df.refined_pairs).all(), "Kraken2 input != refined pairs"
df["J_BA_noise_floor"] = floor_BA * df.U
df["J_BA_net"] = (df.J_BA - df.J_BA_noise_floor).clip(lower=0)
df["J_BA_credible_noise_floor"] = floor_BA_credible * df.U


def frac(a, b):
    t = a + b
    return (a / t.where(t > 0)).astype(float)


df["UMF_upper"] = frac(df.J_BA, df.K_BA)
df["UMF_net"] = frac(df.J_BA_net, df.K_BA)
df["UMF_genus"] = frac(df.J_BA_genus_credible, df.K_BA_genus)
df["U_share_of_refined"] = df.U / df.refined_pairs
df["U_share_microbial_kaiju_BAV"] = (df.J_BA + df.J_V) / df.U
df["U_residual_nonmicrobial_share"] = 1 - df.U_share_microbial_kaiju_BAV

m = meta[["sample_code", "disease_status", "tissue_name", "dna_prep", "country_name"]]
df = m.merge(df, on="sample_code")
pairs = pd.read_csv(f"{ROOT}/results/10_pairs/pairs.tsv", sep="\t", dtype=str)
tier = {**dict(zip(pairs.tumour_code, pairs.tier)), **dict(zip(pairs.host_code, pairs.tier))}
df["pair_tier"] = df.sample_code.map(tier).fillna("")
df.to_csv(f"{OUT}/gate_per_sample.tsv", sep="\t", index=False, float_format="%.6g")


def summarise(g):
    out = dict(n=len(g))
    for c in ("dedup_pairs", "refined_pairs", "U", "K_BA", "K_BA_genus", "J_BA", "J_BA_net",
              "J_BA_genus_credible", "J_BA_genus_hostnoise", "J_V"):
        out[f"sum_{c}"] = int(round(g[c].sum()))
    out["pooled_not_kraken_classified_share_of_dedup"] = (g.dedup_pairs.sum() - g.K_classified.sum()) / g.dedup_pairs.sum()
    out["pooled_U_share_of_refined"] = g.U.sum() / g.refined_pairs.sum()
    out["pooled_U_microbial_share"] = (g.J_BA.sum() + g.J_V.sum()) / g.U.sum()
    out["pooled_UMF_upper"] = g.J_BA.sum() / (g.J_BA.sum() + g.K_BA.sum())
    out["pooled_UMF_net"] = g.J_BA_net.sum() / (g.J_BA_net.sum() + g.K_BA.sum())
    out["pooled_UMF_genus"] = g.J_BA_genus_credible.sum() / (g.J_BA_genus_credible.sum() + g.K_BA_genus.sum())
    for c in ("UMF_upper", "UMF_net", "UMF_genus"):
        v = g[c].dropna()
        out[f"median_{c}"] = v.median()
        out[f"q25_{c}"] = v.quantile(0.25)
        out[f"q75_{c}"] = v.quantile(0.75)
        out[f"n_samples_{c}_ge10pct"] = int((v >= 0.10).sum())
    return pd.Series(out)


grp = [summarise(g).rename((d, t, p)) for (d, t, p), g in df.groupby(["disease_status", "tissue_name", "dna_prep"])]
gs = pd.DataFrame(grp)
gs.index.names = ["disease_status", "tissue_name", "dna_prep"]
gs = gs.reset_index()
allrow = summarise(df)
for k_, v_ in (("disease_status", "ALL"), ("tissue_name", "ALL"), ("dna_prep", "ALL")):
    allrow[k_] = v_
nat = summarise(df[df.dna_prep == "native"])
for k_, v_ in (("disease_status", "ALL"), ("tissue_name", "ALL"), ("dna_prep", "native")):
    nat[k_] = v_
wga = summarise(df[df.dna_prep == "wga"])
for k_, v_ in (("disease_status", "ALL"), ("tissue_name", "ALL"), ("dna_prep", "wga")):
    wga[k_] = v_
gs = pd.concat([gs, pd.DataFrame([nat, wga, allrow])], ignore_index=True)
gs.to_csv(f"{OUT}/gate_by_group.tsv", sep="\t", index=False, float_format="%.4g")

params = dict(escaped_pairs=esc_pairs, escaped_kaiju_BA=esc["BA"], escaped_kaiju_V=esc["V"],
              escaped_kaiju_EUK=esc["EUK"], floor_BA=floor_BA, floor_V=floor_V,
              escaped_BA_credible_genus=esc_credible, floor_BA_credible=floor_BA_credible,
              n_hostnoise_genera=len(noise_genera), taxonomy=TAXDIR, samples=len(df))
json.dump(params, open(f"{OUT}/gate_params.json", "w"), indent=2)
print(json.dumps(params, indent=2))
pd.set_option("display.width", 250)
print(gs[["disease_status", "tissue_name", "dna_prep", "n", "pooled_U_share_of_refined", "pooled_U_microbial_share",
          "pooled_UMF_upper", "pooled_UMF_net", "pooled_UMF_genus", "median_UMF_upper", "median_UMF_net",
          "median_UMF_genus"]].to_string())
