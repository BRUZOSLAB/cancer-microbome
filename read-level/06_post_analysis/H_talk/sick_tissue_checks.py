#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# sick_tissue_checks.py
# Purpose: sick_tissue_checks.py (2026-11-08): the solid tissue of
#          tumor-bearing animals as its own test. Check 3: same tissue,
#          different disease. Native foot of tumor-bearing animals (n=16) vs
#          healthy native foot (n=438), detection by the atlas v5 rule
#          (C_contam_misassign genus_counts_long 'detected') and, as a second
#          rule, Bracken >= 10 reads and >= 1% of Bracken genus reads. Fisher
#          exact.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python sick_tissue_checks.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/sick_tissue_checks.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""sick_tissue_checks.py (2026-11-08): the solid tissue of tumor-bearing animals as its own test.
Check 3: same tissue, different disease. Native foot of tumor-bearing animals (n=16) vs healthy native foot (n=438),
         detection by the atlas v5 rule (C_contam_misassign genus_counts_long 'detected') and, as a second rule,
         Bracken >= 10 reads and >= 1% of Bracken genus reads. Fisher exact.
Check 4: dose-response inside the solid tissue of tumor-bearing animals: WGS cancer DNA fraction (D_tumour_burden)
         vs log10 Bracken share, Spearman with a 2,000-permutation p (seed 1); all 40 host tissues, native 28, foot 20.
Outputs: sick_tissue_check3_foot.tsv, sick_tissue_check4_dose.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
H = Path(__file__).resolve().parent; A = H.parent; R = A.parent / "results/09_tables"
rng = np.random.default_rng(1)
gl = pd.read_csv(A / "C_contam_misassign/tables/genus_counts_long.tsv", sep="\t", usecols=["sample_code", "atlas_name", "detected"])
sa = pd.read_csv(A / "C_contam_misassign/tables/samples_all.tsv", sep="\t").set_index("sample_code")
bz = pd.read_csv(A / "D_tumour_burden/burden_estimates.tsv", sep="\t").set_index("sample_code")
w = pd.read_csv(R / "counts_bracken_genus_wide.tsv", sep="\t").set_index("sample_code")
t = pd.read_csv(R / "taxa_bracken_genus.tsv", sep="\t"); w.columns = [dict(zip(t.taxon_id.astype(str), t.taxon_name)).get(c, c) for c in w.columns]
tot = w.sum(1)
G = ["Acinetobacter", "Stenotrophomonas", "Psychrobacter", "Vibrio", "Endozoicomonas", "Cutibacterium"]
host = sa[sa.disease_status.isin(["matched host", "unmatched host"])]
hf = sa[(sa.disease_status == "healthy") & (sa.tissue_name == "foot") & (sa.dna_prep == "native")].index
xf = host[(host.tissue_name == "foot") & (host.dna_prep == "native")].index
rows = []
for g in G:
    atlas = set(gl[(gl.atlas_name == g) & gl.detected].sample_code)
    brk = set(w.index[(w[g] >= 10) & (w[g] / tot >= 0.01)])
    for rule, S in [("atlas_v5", atlas), ("bracken_10_1pct", brk)]:
        a = int(pd.Index(hf).isin(list(S)).sum()); b = int(pd.Index(xf).isin(list(S)).sum())
        rows.append(dict(genus=g, rule=rule, healthy_k=a, healthy_n=len(hf), sick_foot_k=b, sick_foot_n=len(xf),
                         fisher_p=stats.fisher_exact([[a, len(hf) - a], [b, len(xf) - b]])[1]))
pd.DataFrame(rows).to_csv(H / "sick_tissue_check3_foot.tsv", sep="\t", index=False, float_format="%.4g")
rows = []
for lab, sub in [("all_host_tissues", host), ("native_host_tissues", host[host.dna_prep == "native"]), ("host_foot", host[host.tissue_name == "foot"])]:
    f = bz.wgs_dna_fraction.reindex(sub.index).dropna()
    for g in ["Acinetobacter", "Stenotrophomonas", "Psychrobacter", "Vibrio"]:
        sh = np.log10((w.loc[f.index, g] + 0.5) / (tot.loc[f.index] + 1)).values
        r = stats.spearmanr(f.values, sh)[0]
        c = sum(abs(stats.spearmanr(f.values, rng.permutation(sh))[0]) >= abs(r) for _ in range(2000))
        rows.append(dict(set=lab, genus=g, n=len(f), cancer_dna_median=f.median(), spearman=r, perm_p=(c + 1) / 2001))
pd.DataFrame(rows).to_csv(H / "sick_tissue_check4_dose.tsv", sep="\t", index=False, float_format="%.4g")
print(open(H / "sick_tissue_check3_foot.tsv").read()); print(open(H / "sick_tissue_check4_dose.tsv").read())

# Check 5 (added 2026-11-08): the "higher in tumor" skin genera by group, both rules. Is it hemolymph, sick animal, or prep?
hostm = sa.disease_status.isin(["matched host", "unmatched host"])
groups = {"healthy_foot_native": sa.index[(sa.disease_status == "healthy") & (sa.tissue_name == "foot") & (sa.dna_prep == "native")],
          "sick_foot_native": sa.index[hostm & (sa.tissue_name == "foot") & (sa.dna_prep == "native")],
          "sick_tissue_native": sa.index[hostm & (sa.dna_prep == "native")],
          "healthy_hemolymph_wga": sa.index[(sa.disease_status == "healthy") & (sa.tissue_name == "haemolymph")],
          "tumor_hemolymph_wga": sa.index[(sa.disease_status == "tumor") & (sa.dna_prep == "wga")],
          "tumor_hemolymph_native": sa.index[(sa.disease_status == "tumor") & (sa.dna_prep == "native")]}
rows = []
for g in ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Streptococcus"]:
    atl = set(gl[(gl.atlas_name == g) & gl.detected].sample_code); brk = set(w.index[(w[g] >= 10) & (w[g] / tot >= 0.01)])
    for k, s in groups.items():
        rows.append(dict(genus=g, group=k, n=len(s), atlas_k=int(pd.Index(s).isin(list(atl)).sum()), bracken_k=int(pd.Index(s).isin(list(brk)).sum())))
pd.DataFrame(rows).to_csv(H / "sick_tissue_check5_skin_by_group.tsv", sep="\t", index=False)
print(open(H / "sick_tissue_check5_skin_by_group.tsv").read())
