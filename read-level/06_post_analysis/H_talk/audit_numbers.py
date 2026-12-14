#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# audit_numbers.py
# Purpose: recompute every number the talk quotes from the current source files
#          (25 Oct 2026).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_numbers.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_numbers.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""audit_numbers.py - recompute every number the talk quotes from the current source files (25 Oct 2026).

Prints one line per number: slide, item, recomputed value, source. Also writes
check_genus_by_group_v5.tsv: detection by group for the R8 genera under the atlas v5 rule
(C_contam_misassign/tables/genus_counts_long.tsv, which reproduces atlas/tables/atlas_genus.tsv
exactly), so R8 uses the same "detected" as the atlas slides.
"""
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent.parent
ROOT = A.parent
out = []


def rec(slide, item, value, source):
    out.append((slide, item, value, source))


# ---------------- cohort
md = pd.read_csv(ROOT / "results/09_tables/sample_metadata.tsv", sep="\t")
rec("R0", "libraries", len(md), "results/09_tables/sample_metadata.tsv")
rec("R0", "by disease_status", md.disease_status.value_counts().to_dict(), "same")
rec("R0", "countries / locations", (md.country_name.nunique(), md.location_name.nunique()), "same")
rec("R0", "years", (int(md.sampling_year.min()), int(md.sampling_year.max())), "same")
rec("R0", "median non-host pairs", float(md.nonhost_pairs.median()), "same")

# ---------------- atlas
at = pd.read_csv(ROOT / "atlas/tables/atlas_genus.tsv", sep="\t")
sm = pd.read_csv(ROOT / "atlas/tables/samples.tsv", sep="\t")
rec("R3", "atlas rows / genera", (len(at), at.taxon_id.nunique()), "atlas/tables/atlas_genus.tsv")
rec("R3", "healthy samples by tissue", sm.tissue.value_counts().to_dict(), "atlas/tables/samples.tsv")
foot = at[at.tissue == "foot"].set_index("taxon_name")
for g in ["Vibrio", "Pseudomonas", "Arcobacteraceae", "Acinetobacter", "Endozoicomonas", "Cutibacterium",
          "Staphylococcus", "Leclercia", "Stenotrophomonas", "Psychrobacter"]:
    r = foot.loc[g]
    rec("R3", f"foot {g}: prev [CI] blast",
        (round(r.prevalence, 3), round(r.prevalence_ci95_low, 3), round(r.prevalence_ci95_high, 3),
         round(r.prevalence_blast_approved, 3)), "atlas_genus.tsv")
BATCH = {"HMT73CCXX", "HNN5MDSXY", "HNTVHDSXY", "HTH7TDSXY"}
mant = sm[sm.tissue == "mantle"]
rec("R3", "mantle on batch flowcells", f"{mant.flowcell.isin(BATCH).sum()}/{len(mant)}", "samples.tsv")

# site range for Vibrio (detections long, foot)
dl = pd.read_csv(ROOT / "atlas/tables/detections_genus_long.tsv", sep="\t")
fs = sm[sm.tissue == "foot"]
vib = set(dl[(dl.taxon_name == "Vibrio") & dl.detected].sample_code)
site = fs.assign(v=fs.sample_code.isin(vib)).groupby("location_name").v.agg(["sum", "size"])
rec("R3", "Vibrio by site: Baiona, Plymouth, n sites",
    (f"{int(site.loc['Baiona','sum'])}/{int(site.loc['Baiona','size'])}",
     f"{int(site.loc['Plymouth','sum'])}/{int(site.loc['Plymouth','size'])}", len(site)), "detections_genus_long.tsv")

# ---------------- T1 depth
rs = pd.read_csv(A / "A_stats_depth/T1_depth/ranking_stability.tsv", sep="\t")
r = rs[(rs.rule == "A_kraken2") & (rs.group == "healthy_foot") & (rs.reference == "full_all")]
rec("R3", "rank stability foot (N_target: spearman, top10)",
    {int(n): (round(s, 2), int(t)) for n, s, t in zip(r.N_target, r.spearman, r.top10_overlap)}, "T1_depth/ranking_stability.tsv")
r = rs[(rs.rule == "A_kraken2") & (rs.group == "healthy_foot") & (rs.reference == "full_retained")]
rec("R3", "rank stability foot vs retained (N_target: spearman, top10)",
    {int(n): (round(s, 2), int(t)) for n, s, t in zip(r.N_target, r.spearman, r.top10_overlap)}, "same")
nm = pd.read_csv(A / "A_stats_depth/T1_depth/named_movers.tsv", sep="\t")
for g in ["Cutibacterium", "Staphylococcus", "Leclercia"]:
    x = nm[(nm.rule == "A_kraken2") & (nm.group == "healthy_foot") & (nm.taxon_name == g)]
    rec("R4", f"{g}: full_all / full_retained / matched by N_target",
        {int(n): (round(a, 3), round(b, 3), round(c, 3)) for n, a, b, c in
         zip(x.N_target, x.prevalence_full_all, x.prevalence_full_retained, x.prevalence_matched)}, "T1_depth/named_movers.tsv")

# ---------------- T3 clustering
cs = pd.read_csv(A / "A_stats_depth/T3_clustering/clustering_summary_foot.tsv", sep="\t")
rec("R3", "median ICC (location, country)", tuple(round(v, 3) for v in cs.set_index("cluster_level").loc[["location", "country"], "icc_median"]), "T3_clustering/clustering_summary_foot.tsv")
ac = pd.read_csv(A / "A_stats_depth/T3_clustering/atlas_genus_clustered.tsv", sep="\t")
v = ac[(ac.tissue == "foot") & (ac.taxon_name == "Vibrio")].iloc[0]
rec("R3", "Vibrio clustered row", {c: (round(v[c], 3) if isinstance(v[c], float) else v[c]) for c in ac.columns
                                   if any(k in c for k in ("icc", "boot", "deff", "wilson"))}, "T3_clustering/atlas_genus_clustered.tsv")

# ---------------- B negative controls
pc = pd.read_csv(A / "B_negative_controls/tables/pure_cockle_atlas_control.tsv", sep="\t")
q = pc[(pc.rule == "atlas_v5") & (pc.group == "foot") & (pc.denominator == "real") & (pc.confidence.astype(str) == "0.05")]
for inp in ["escaped", "frags", "sim"]:
    for des in ["matched_calibrated", "matched_worstcase"]:
        x = q[(q.input == inp) & (q.design == des) & (q.genus == "ANY")]
        if len(x):
            rec("R2", f"ANY false detection foot, {inp}, {des} (mean, p97.5)", (x.mean_prevalence_pct.iloc[0], x.p97_5_pct.iloc[0]), "pure_cockle_atlas_control.tsv")
for g in ["Pseudoxanthomonas", "Obesumbacterium", "Microbispora", "Vibrio"]:
    x = q[(q.input == "escaped") & (q.design == "matched_worstcase") & (q.genus == g)]
    rec("R2", f"worst case escaped foot {g} (mean, p97.5, atlas)", (x.mean_prevalence_pct.iloc[0], x.p97_5_pct.iloc[0], x.atlas_prevalence_pct.iloc[0]), "same")
q1 = pc[(pc.rule == "atlas_v5") & (pc.group == "foot") & (pc.denominator == "real") & (pc.confidence.astype(str) == "0.1") & (pc.design == "matched_calibrated") & (pc.genus == "ANY")]
rec("R2", "calibrated ANY foot at conf 0.1 (input: mean)", dict(zip(q1.input, q1.mean_prevalence_pct.round(3))), "same")
ft = pd.read_csv(A / "B_negative_controls/tables/floor_table.tsv", sep="\t")
rec("R2", "floor table (input, classifier, conf: microbial %, bacteria %)",
    {f"{a}|{b[:6]}|{c}": (m, ba) for a, b, c, m, ba in zip(ft.input, ft.classifier, ft.confidence, ft.microbial_pct, ft.bacteria_pct)}, "floor_table.tsv")
ng = pd.read_csv(A / "B_negative_controls/tables/named_genera.tsv", sep="\t")
z = ng[ng.genus.isin(["Leclercia", "Renibacterium", "Cutibacterium", "Corynebacterium"])]
rec("R2", "named genera max reads (kraken2, kaiju) over all inputs", z.groupby("genus")[["kraken2_reads", "kaiju_reads"]].max().to_dict("index"), "named_genera.tsv")
sn = pd.read_csv(A / "B_negative_controls/tables/sample_signal_to_noise.tsv", sep="\t")
rec("R1/R2", "Kraken2 S/N worst case: median, share >5x", (round(sn.kraken_sn_worstcase.median(), 1), round((sn.kraken_sn_worstcase > 5).mean(), 3)), "sample_signal_to_noise.tsv")

# ---------------- C contamination and misassignment
tp = pd.read_csv(A / "C_contam_misassign/tables/t4_patterns.tsv", sep="\t").set_index("taxon")
rec("R4", "rho rel vs load (native): Cutibacterium, Staphylococcus, Vibrio",
    tuple(round(tp.loc[g, "rho_rel_vs_load"], 2) if g in tp.index else None for g in ["Cutibacterium", "Staphylococcus", "Vibrio"]), "t4_patterns.tsv")
sa = pd.read_csv(A / "C_contam_misassign/tables/sensitivity_atlas_genus.tsv", sep="\t")
f = sa[(sa.tissue == "foot") & (sa.removed_in.fillna("") == "")]
rec("R4", "max foot prevalence change, retained taxa, without 34 genera (points)", round(((f.prevalence_no_human - f.prevalence) * 100).max(), 2), "sensitivity_atlas_genus.tsv")
ver = pd.read_csv(A / "C_contam_misassign/tables/t4_verdicts.tsv", sep="\t")
rec("R4", "T4 risk counts", ver.contamination_risk.value_counts().to_dict(), "t4_verdicts.tsv")
ms = pd.read_csv(A / "C_contam_misassign/mags/mag_summary.tsv", sep="\t").set_index("group")
for g in ms.index:
    r = ms.loc[g]
    rec("R5", f"MAG {g}", (round(r.bin_length / 1e6, 2), f"{r.markers_present:.0f}/{r.markers_total:.0f}", str(r.gtdb_hit1)[:70], str(r["name"])[:60]), "mags/mag_summary.tsv")
msa = A / "C_contam_misassign/tables/renibacterium_msa.tsv"
if msa.exists():
    m = pd.read_csv(msa, sep="\t")
    rec("R5", "msa table (first cols)", m.iloc[:, :8].to_dict("records")[:10], "renibacterium_msa.tsv")
ti = pd.read_csv(A / "C_contam_misassign/tables/t5_identity_pooled.tsv", sep="\t")
rec("R5", "t5 identity pooled", ti.round(3).to_dict("records")[:12], "t5_identity_pooled.tsv")

# ---------------- D burden
bz = pd.read_csv(A / "D_tumour_burden/burden_estimates.tsv", sep="\t")
tum = bz[bz.disease_status == "tumor"]
host = bz[bz.disease_status != "tumor"]
rec("R6", "tumour burden_estimate median; WGS host median", (round(tum.burden_estimate.median(), 3), round(host.wgs_dna_fraction.median(), 3)), "burden_estimates.tsv")
rec("R6", "host WGS fraction median by tissue+prep", host.groupby(["tissue", "dna_prep"]).wgs_dna_fraction.median().round(3).to_dict(), "same")

# ---------------- paired
pw = pd.read_csv(A / "A_stats_depth/paired_all_tiers/pairs_with_caveats.tsv", sep="\t")
tc = [c for c in pw.columns if "tier" in c.lower()][0]
rec("R6", "pairs by tier", pw[tc].value_counts().sort_index().to_dict(), "pairs_with_caveats.tsv")
pr = pd.read_csv(A / "A_stats_depth/paired_all_tiers/paired_results_bracken_genus.tsv", sep="\t")
for des in ["all38", "tiers123_n22", "tiers12_n17", "tier1_n9"]:
    x = pr[(pr.design == des)]
    rec("R7", f"{des}: tested, q<0.05 taxa", (len(x), sorted(x[x.q_bh < 0.05].taxon_name)), "paired_results_bracken_genus.tsv")
for g in ["Acinetobacter", "Stenotrophomonas", "Psychrobacter", "Staphylococcus", "Cutibacterium", "Corynebacterium", "Endozoicomonas"]:
    for des in ["all38", "tiers12_n17"]:
        x = pr[(pr.design == des) & (pr.taxon_name == g)]
        if len(x):
            x = x.iloc[0]
            rec("R7", f"{g} {des}: fold(median), lower/higher, q",
                (round(float(np.exp(x.median_clr_diff)), 3), f"lower {int(x.n_pairs - x.n_tumour_higher)} higher {int(x.n_tumour_higher)} of {int(x.n_pairs)}", float(x.q_bh)), "same")
t4 = pd.read_csv(A / "A_stats_depth/paired_all_tiers/tier4_prep_diagnostic_bracken_genus.tsv", sep="\t")
sc = [c for c in t4.columns if "sign" in c.lower() or "flip" in c.lower() or "follow" in c.lower()]
rec("R7", "tier-4 diagnostic columns with sign/flip", {c: t4[c].value_counts().to_dict() for c in sc}, "tier4_prep_diagnostic_bracken_genus.tsv")

# ---------------- R8: detection by group under the atlas v5 rule
gl = pd.read_csv(A / "C_contam_misassign/tables/genus_counts_long.tsv", sep="\t",
                 usecols=["sample_code", "taxon_name", "atlas_name", "detected"])
sa_ = pd.read_csv(A / "C_contam_misassign/tables/samples_all.tsv", sep="\t")


def grp(r):
    if r.disease_status == "healthy":
        return f"healthy_{r.tissue_name}_{r.dna_prep}"
    if r.disease_status == "tumor":
        return f"tumour_haemolymph_{r.dna_prep}"
    return f"host_tissue_{r.dna_prep}"


sa_["group"] = sa_.apply(grp, axis=1)
rows = []
for gname in ["Acinetobacter", "Stenotrophomonas", "Psychrobacter"]:
    det = set(gl[(gl.atlas_name == gname) & gl.detected].sample_code)
    for g, s in sa_.groupby("group"):
        rows.append({"group": g, "genus": gname, "n": len(s), "k": int(s.sample_code.isin(det).sum()),
                     "prevalence_rule": s.sample_code.isin(det).mean()})
v5 = pd.DataFrame(rows)
v5.to_csv(A / "H_talk/check_genus_by_group_v5.tsv", sep="\t", index=False, float_format="%.4g")
rec("R8", "v5-rule detection % by group",
    v5.assign(p=(v5.prevalence_rule * 100).round(1)).pivot(index="genus", columns="group", values="p").to_dict("index"), "check_genus_by_group_v5.tsv (new)")
rec("R8", "v5-rule n by group", v5.groupby("group").n.first().to_dict(), "same")
c1 = pd.read_csv(A / "H_talk/check1_haemolymph_matched.tsv", sep="\t")
rec("R8", "check1 perm p (tumour WGA vs healthy haem WGA, Bracken shares)", dict(zip(c1.genus, c1.perm_p.round(3))), "check1_haemolymph_matched.tsv")
c2 = pd.read_csv(A / "H_talk/check2_dose_response.tsv", sep="\t")
rec("R8", "dose-response max |rho|, min p", (round(c2.spearman_vs_burden.abs().max(), 3), round(c2.perm_p.min(), 3)), "check2_dose_response.tsv")

# ---------------- power
pt = pd.read_csv(A / "A_stats_depth/T7_power/power_table.tsv", sep="\t")
rec("R10", "paired fold at measured SD (n, alpha, dist)", {f"{n}|{a}|{d}": f for n, a, d, f in zip(pt.n, pt.alpha, pt.dist, pt.fold_at_measured_paired_sd) if pd.notna(f)}, "T7_power/power_table.tsv")
hc = pd.read_csv(A / "A_stats_depth/T7_power/haemolymph_nH_curve.tsv", sep="\t")
rec("R10", "healthy-haemolymph fold (n_H, alpha)", {f"{n}|{a}": f for n, a, f in zip(hc.n_H, hc.alpha, hc.fold_at_measured_within_sd)}, "T7_power/haemolymph_nH_curve.tsv")

# ---------------- GTDB naming
mc = A / "E_gtdb/naming/mapping_class_summary.tsv"
if mc.exists():
    rec("backup", "GTDB mapping classes", pd.read_csv(mc, sep="\t").to_dict("records"), "E_gtdb/naming/mapping_class_summary.tsv")

for s, i, v, src in out:
    print(f"[{s}] {i}: {v}    <{src}>")
