#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# audit2.py
# Purpose: follow-ups from figure_audit.py: (a) why the mean abundance differs
#          from the atlas, (b) is tumour haemolymph really lower in microbial
#          DNA than matched host tissue, on clean measures, (c) skin genera per
#          sequenced pair in the pairs, (d) dilution in healthy foot alone
#          against the low-count null, (e) paired results within Spain.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/audit2.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/audit2.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""audit2.py - follow-ups from figure_audit.py: (a) why the mean abundance differs from the atlas,
(b) is tumour haemolymph really lower in microbial DNA than matched host tissue, on clean measures,
(c) skin genera per sequenced pair in the pairs, (d) dilution in healthy foot alone against the
low-count null, (e) paired results within Spain.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
A = HERE.parent.parent
C = A / "C_contam_misassign"
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_rows", 100)
rng = np.random.default_rng(20261101)
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
pairs = pd.read_csv(A / "A_stats_depth/paired_all_tiers/pairs_with_caveats.tsv", sep="\t")
atlas = pd.read_csv(A.parent / "atlas/tables/atlas_genus.tsv", sep="\t")


def spear(x, y):
    return float(np.corrcoef(pd.Series(np.asarray(x, float)).rank(), pd.Series(np.asarray(y, float)).rank())[0, 1])


print("== a. merged_rel sums per sample")
hf = s[s.tissue == "healthy_foot"]
x = g[g.sample_code.isin(hf.index)]
sm = x.groupby("sample_code").agg(sum_rel=("merged_rel", "sum"), max_rel=("merged_rel", "max"), genera=("taxon_id", "size"), sum_reads=("merged_reads", "sum"))
sm["N_merged"] = hf.N_merged
print(sm.sum_rel.describe().round(3).to_string())
print(sm.sort_values("sum_rel", ascending=False).head(6).round(3).to_string())
print("foot samples with N_merged == 0:", int((hf.N_merged == 0).sum()), "| merged_rel non-finite rows:", int((~np.isfinite(x.merged_rel)).sum()))
print("samples absent from counts:", len(set(hf.index) - set(x.sample_code)))
f = atlas[atlas.tissue == "foot"].set_index("taxon_id")
for nm in ["Vibrio", "Clostridium", "Paenibacillus", "Treponema"]:
    r = x[x.taxon_name == nm].set_index("sample_code").merged_rel.reindex(hf.index).fillna(0)
    t = f[f.taxon_name == nm].iloc[0]
    kr = x[x.taxon_name == nm].set_index("sample_code").kraken_rel.reindex(hf.index).fillna(0)
    print(nm, "atlas mean", round(t.mean_rel_abundance, 5), "merged mean", round(r.mean(), 5), "merged mean excl. top sample", round(r.drop(r.idxmax()).mean(), 5), "kraken mean", round(kr.mean(), 5), "top", r.idxmax(), round(r.max(), 3))

print("\n== b. microbial load, tumour / host, per pair (load = N/raw pairs x 1e6)")
for lab, p in [("all38", pairs), ("tiers123", pairs[pairs.tier <= 3]), ("tiers12 (both native)", pairs[pairs.tier <= 2]), ("tier1", pairs[pairs.tier == 1])]:
    t, h = p.tumour_code.to_numpy(), p.host_code.to_numpy()
    for col in ("N_merged", "N_kraken"):
        lr = np.log((s[col][t].to_numpy() / s.raw_pairs[t].to_numpy()) / (s[col][h].to_numpy() / s.raw_pairs[h].to_numpy()))
        print(f"{lab:24s} {col:9s} n {len(p)}: tumour/host median {np.exp(np.median(lr)):.2f}; tumour lower in {int((lr < 0).sum())}")
    fr = np.log((s.N_merged[t].to_numpy() / s.nonhost_pairs[t].to_numpy()) / (s.N_merged[h].to_numpy() / s.nonhost_pairs[h].to_numpy()))
    print(f"{lab:24s} N/nonhost   : tumour/host median {np.exp(np.median(fr)):.2f}; tumour lower in {int((fr < 0).sum())}")
print("load by group, medians", s.groupby(["group", "dna_prep"]).load_per_M_raw.median().round(1).to_dict())

print("\n== c. skin genera in the pairs (reads per sequenced pair, tumour/host)")
for nm in ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Acinetobacter", "Stenotrophomonas", "Psychrobacter", "Vibrio"]:
    r = g[g.taxon_name == nm].set_index("sample_code").merged_reads.reindex(s.index).fillna(0)
    for lab, p in [("all38", pairs), ("tiers12", pairs[pairs.tier <= 2])]:
        t, h = p.tumour_code.to_numpy(), p.host_code.to_numpy()
        lr = np.log(((r[t].to_numpy() + .5) / s.raw_pairs[t].to_numpy()) / ((r[h].to_numpy() + .5) / s.raw_pairs[h].to_numpy()))
        print(f"{nm:18s} {lab:8s} tumour/host median {np.exp(np.median(lr)):.2f}; tumour lower {int((lr < 0).sum())}/{len(p)}")

print("\n== d. dilution in healthy foot only, against the low-count null")
fn = hf[(hf.dna_prep == "native") & (hf.N_merged > 0)]
N, load = fn.N_merged.to_numpy(int), fn.load_per_M_raw.to_numpy(float)
for nm in ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Vibrio", "Shewanella", "Pseudoalteromonas", "Endozoicomonas", "Tenacibaculum", "Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter"]:
    r = g[g.taxon_name == nm].set_index("sample_code").merged_reads.reindex(fn.index).fillna(0).to_numpy(int)
    k = r >= 5
    obs = spear(np.log(r[k] / N[k]), np.log(load[k]))
    nl = []
    for _ in range(2000):
        y = rng.binomial(N, np.clip(rng.permutation(r / N), 0, 1))
        q = y >= 5
        nl.append(spear(np.log(y[q] / N[q]), np.log(load[q])))
    nl = np.array(nl)
    print(f"{nm:18s} rho {obs:.2f} n {int(k.sum())}; null mean {nl.mean():.2f}; 2.5% {np.quantile(nl, .025):.2f}; beyond {obs < np.quantile(nl, .025)}")

print("\n== e. pairs in Spain, CLR values as saved")
cm = pd.read_csv(A / "A_stats_depth/paired_all_tiers/clr_matrix_all38_bracken_genus.tsv", sep="\t").set_index("sample_code")
TID = {"Acinetobacter": "469", "Stenotrophomonas": "40323", "Psychrobacter": "497"}
for lab, p in [("Spain", pairs[pairs.country == "Spain"]), ("Spain tiers123", pairs[(pairs.country == "Spain") & (pairs.tier <= 3)])]:
    for nm, tid in TID.items():
        dv = cm.loc[p.tumour_code, tid].astype(float).to_numpy() - cm.loc[p.host_code, tid].astype(float).to_numpy()
        print(f"{lab}: {nm} lower {int((dv < 0).sum())}/{len(p)}; ties {int((dv == 0).sum())}")
print("finished")
