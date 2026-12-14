#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 07_flag_atlas.py
# Purpose: T4 verdicts, atlas_genus_flagged.tsv, sensitivity analysis.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/07_flag_atlas.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/07_flag_atlas.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""07_flag_atlas.py - T4 verdicts, atlas_genus_flagged.tsv, sensitivity analysis.

Uniform T4 rule (human-associated genera; one evidence line per taxon):
  D dilution      Spearman rho(log rel. abundance, log microbial load), native libraries with
                  >= 5 reads, <= -0.40 (marine controls Vibrio, Arcobacteraceae, Endozoicomonas,
                  Shewanella, Pseudoalteromonas, Psychrobacter: -0.04 to -0.32)
  F decontam      frequency method, load proxy, native, p < 0.1 (>= 1 or >= 5 reads)
  B batch         atlas flag flowcell_batch, or >= 50% of its detections on one flowcell
  M depth         prevalence in healthy foot falls by >= 40% (relative) at matched depth
                  (../A_stats_depth/T1_depth/named_movers.tsv; only where that table has it)
  P paired        higher in tumour than matched host tissue (all 38 pairs, q_bh < 0.05,
                  ../A_stats_depth/paired_all_tiers/paired_results_bracken_genus.tsv). Tumour
                  haemolymph carries less microbial DNA than host tissue, so a constant
                  contaminant rises in relative abundance there
  R read level    reads >= 99% identical (median) to a human-associated species genome and
                  breadth >= 50% of the uniform expectation: genuine DNA of a human strain
risk = high      R and >= 2 of {D, F, B, M, P}; or F and B together (a run-borne cluster)
       moderate  >= 1 of {D, F, B, M, P}
       low       none
Non-T4 atlas genera: contamination_risk from F and B only ("not in T4 battery").
T5 genera (Leclercia, Renibacterium): the T5 decision from misassignment_report.md.

Sensitivity: the healthy atlas recomputed (sensitivity.py) (0) with nothing removed (must equal
atlas_genus.tsv), (1) without the high-risk genera, (2) without high + moderate human-associated
genera. Outputs: atlas_genus_flagged.tsv, tables/t4_verdicts.tsv,
tables/sensitivity_atlas_genus.tsv, tables/sensitivity_summary.md
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sensitivity as SE  # noqa: E402

C = HERE.parent
T = C / "tables"
A = C.parent / "A_stats_depth"
ROOT = C.parent.parent
atlas = pd.read_csv(ROOT / "atlas/tables/atlas_genus.tsv", sep="\t")
pat = pd.read_csv(T / "t4_patterns.tsv", sep="\t")
dc = pd.read_csv(T / "decontam_all_genera.tsv", sep="\t")
rl = pd.read_csv(T / "readlevel_summary.tsv", sep="\t") if (T / "readlevel_summary.tsv").exists() else None
movers = pd.read_csv(A / "T1_depth/named_movers.tsv", sep="\t") if (A / "T1_depth/named_movers.tsv").exists() else None
paired = pd.read_csv(A / "paired_all_tiers/paired_results_bracken_genus.tsv", sep="\t") \
    if (A / "paired_all_tiers/paired_results_bracken_genus.tsv").exists() else None
T5 = {83654: ("moderate", "T5: Leclercia, genus (decision of 2026-10-18); origin unresolved. Not an LCA "
              "misassignment: reads 99.3% to L. adecarboxylata, MAG (1.55 Mb, fragmentary) skani ANI 98.5% "
              "to GTDB L. adecarboxylata; see misassignment_report.md"),
      1645: ("moderate", "T5: genuine DNA of one undescribed Renibacterium lineage (not R. salmoninarum; no msa/p57); "
             "not a misassignment; MAG 2.65 Mb, 52/56 markers, skani ANI 94.4% (AF 87%) to R. salmoninarum: "
             "report as 'Renibacterium sp.'; flowcell dependence within site/year "
             "(verification_v2 q=0.011) keeps processing contamination open; see misassignment_report.md")}

rows = []
for r in pat[~pat.habitat.isin(["marine_control", "run_contaminant_control", "T5"])].itertuples(index=False):
    ev, tags = [], []
    D = r.rho_rel_vs_load_ge5 <= -0.40 if pd.notna(r.rho_rel_vs_load_ge5) else False
    ev.append(f"dilution rho={r.rho_rel_vs_load_ge5:.2f} (n={int(r.n_native_ge5) if pd.notna(r.n_native_ge5) else 0})")
    pF = np.nanmin([r.decontam_p_load_native, r.decontam_p_load_native_ge5])
    F = bool(pF < 0.1)
    ev.append(f"decontam p={pF:.2g}")
    fl = atlas[atlas.taxon_id == r.taxon_id]["flags"].fillna("").str.cat(sep=";")
    B = ("flowcell_batch" in fl) or (pd.notna(r.top_flowcell_share) and r.top_flowcell_share >= 0.5
                                     and r.n_detected >= 4)
    ev.append(f"top flowcell {r.top_flowcell} {r.top_flowcell_share:.0%} of detections" if pd.notna(
        r.top_flowcell_share) else "no detections")
    M = False
    if movers is not None:
        m = movers[(movers.taxon_id == r.taxon_id) & (movers.group == "healthy_foot")]
        if len(m):
            m = m.iloc[0]
            M = m.prevalence_matched <= 0.6 * m.prevalence_full_all
            ev.append(f"healthy-foot prevalence {m.prevalence_full_all:.0%} -> {m.prevalence_matched:.0%} at matched depth")
    P = False
    if paired is not None:
        p_ = paired[(paired.design == "all38") & (paired.taxon_id == r.taxon_id)]
        if len(p_):
            p_ = p_.iloc[0]
            P = (p_.q_bh < 0.05) and (p_.mean_clr_diff > 0)
            ev.append(f"paired all38: tumour higher in {int(p_.n_tumour_higher)}/38, q={p_.q_bh:.2g}")
    R = False
    if rl is not None:
        x = rl[rl.set == r.taxon]
        if len(x):
            good = x[(x.best_in_genus_median_identity >= 0.99) &
                     (x.get("best_breadth_ratio", x.get("claimed_breadth_ratio")).fillna(
                         x.claimed_breadth_ratio) >= 0.5)]
            R = len(good) > 0
            ev.append("read level: " + "; ".join(
                f"{s} {int(m_)} pairs, {sp} median id {mi:.3f}, breadth ratio {br:.2f}, Gini {gi:.2f} (exp {ge:.2f})"
                for s, m_, sp, mi, br, gi, ge in zip(
                    x["sample"], x.report_clade_pairs, x.best_in_genus, x.best_in_genus_median_identity,
                    x.get("best_breadth_ratio", x.claimed_breadth_ratio).fillna(x.claimed_breadth_ratio),
                    x.get("best_gini", x.claimed_gini).fillna(x.claimed_gini),
                    x.get("best_gini_expected", x.claimed_gini_expected).fillna(x.claimed_gini_expected))))
    n_pat = sum([D, F, B, M, P])
    if (R and n_pat >= 2) or (F and B):
        risk = "high"
    elif n_pat >= 1:
        risk = "moderate"
    else:
        risk = "low"
    tags = "".join(k for k, v in zip("DFBMPR", [D, F, B, M, P, R]) if v)
    if risk == "high":
        verdict = (f"contaminant: genuine human-associated ({r.habitat}) DNA with a contamination pattern; "
                   "not cockle microbiota")
    elif risk == "moderate":
        verdict = f"contamination risk: human-associated ({r.habitat}); pattern partly contaminant-like"
    else:
        verdict = f"no contamination pattern detected (human-associated {r.habitat} genus; too rare to test well)"
    rows.append(dict(taxon_id=r.taxon_id, taxon=r.taxon, habitat=r.habitat, n_detected_all563=r.n_detected,
                     evidence_tags=tags, contamination_risk=risk, verdict=verdict, evidence="; ".join(ev)))
ver = pd.DataFrame(rows)
ver.to_csv(T / "t4_verdicts.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- flagged atlas
nat5 = dc[dc.set == "native_ge5"].set_index("taxon_id")
nat1 = dc[dc.set == "native"].set_index("taxon_id")
vmap = ver.set_index("taxon_id")
out = atlas.copy()
risk, verd, evid = [], [], []
for r in out.itertuples(index=False):
    if r.taxon_id in T5:
        rk, vd = T5[r.taxon_id]
        risk.append(rk); verd.append(vd)
        p1 = nat1.decontam_p_load.get(r.taxon_id, np.nan)
        evid.append(f"decontam p={p1:.2g}; flags={r.flags if isinstance(r.flags, str) else ''}")
    elif r.taxon_id in vmap.index:
        v = vmap.loc[r.taxon_id]
        risk.append(v.contamination_risk); verd.append(v.verdict); evid.append(v.evidence)
    else:
        p1 = np.nanmin([nat1.decontam_p_load.get(r.taxon_id, np.nan), nat5.decontam_p_load.get(r.taxon_id, np.nan)])
        fl = r.flags if isinstance(r.flags, str) else ""
        F = bool(p1 < 0.1)
        B = "flowcell_batch" in fl
        risk.append("moderate" if (F or B) else ("low" if np.isfinite(p1) else "not_assessed"))
        verd.append("not in T4 battery: decontam/batch screen only")
        evid.append(f"decontam p={p1:.2g}" + ("; flowcell_batch" if B else "") if np.isfinite(p1)
                    else "present in < 10 native samples: decontam not run" + ("; flowcell_batch" if B else ""))
out["contamination_risk"] = risk
out["contamination_verdict"] = verd
out["contamination_evidence"] = evid
out.to_csv(C / "atlas_genus_flagged.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- sensitivity
g = pd.read_csv(T / "genus_counts_long.tsv", sep="\t")
s = pd.read_csv(T / "samples_all.tsv", sep="\t")
a0, _ = SE.atlas(g, s, frozenset())
chk = atlas[["tissue", "taxon_id", "n_detected"]].merge(a0[["tissue", "taxon_id", "n_detected"]],
                                                         on=["tissue", "taxon_id"], how="outer",
                                                         suffixes=("_atlas", "_recomputed"))
n_diff = int((chk.n_detected_atlas.fillna(-1) != chk.n_detected_recomputed.fillna(-1)).sum())
high = set(ver[ver.contamination_risk == "high"].taxon_id)
hm = set(ver[ver.contamination_risk.isin(["high", "moderate"])].taxon_id)
a1, _ = SE.atlas(g, s, frozenset(high))
a2, _ = SE.atlas(g, s, frozenset(hm))
names = dict(zip(atlas.taxon_id, atlas.taxon_name))
names.update(dict(zip(g.taxon_id, g.atlas_name)))
m = a0.merge(a1, on=["tissue", "taxon_id"], how="outer", suffixes=("", "_no_high")).merge(
    a2.add_suffix("_no_human").rename(columns={"tissue_no_human": "tissue", "taxon_id_no_human": "taxon_id"}),
    on=["tissue", "taxon_id"], how="outer")
m.insert(2, "taxon_name", m.taxon_id.map(names))
m["removed_in"] = np.select([m.taxon_id.isin(high), m.taxon_id.isin(hm)], ["no_high,no_human", "no_human"], "")
m.to_csv(T / "sensitivity_atlas_genus.tsv", sep="\t", index=False)
lines = ["# Sensitivity: healthy-tissue genus atlas with and without the flagged taxa", "",
         f"Recomputation check (nothing removed vs atlas/tables/atlas_genus.tsv): {n_diff} rows differ in n_detected.",
         "", f"High-risk set removed in (1) ({len(high)}): " + ", ".join(sorted(names.get(t, str(t)) for t in high)),
         f"High+moderate human-associated set removed in (2) ({len(hm)}): " +
         ", ".join(sorted(names.get(t, str(t)) for t in hm)), ""]
for t in ["foot", "mantle", "haemolymph"]:
    lines.append(f"## {t}")
    for lab, suf in (("full", ""), ("(1) without high-risk", "_no_high"), ("(2) without human-associated", "_no_human")):
        x = m[(m.tissue == t) & m[f"class{suf}"].isin(["core", "common"])].sort_values(f"prevalence{suf}",
                                                                                     ascending=False)
        lines.append(f"- {lab}: " + ", ".join(f"{names.get(i, i)} {p:.0%} ({c})" for i, p, c in
                                              zip(x.taxon_id, x[f"prevalence{suf}"], x[f"class{suf}"])))
    x = m[(m.tissue == t) & (m.removed_in == "")]
    for suf, lab in (("_no_high", "(1)"), ("_no_human", "(2)")):
        dp = (x[f"prevalence{suf}"].fillna(0) - x.prevalence.fillna(0))
        ch = x[(x["class"].fillna("absent") != x[f"class{suf}"].fillna("absent"))]
        lines.append(f"- {lab} retained taxa: max prevalence change {dp.max():+.1%} "
                     f"({names.get(x.taxon_id.iloc[int(np.argmax(dp.to_numpy()))], '')}), "
                     f"detections gained {int((x[f'n_detected{suf}'].fillna(0) - x.n_detected.fillna(0)).sum())}; "
                     f"class changes: " + (", ".join(f"{names.get(i, i)} {a}->{b}" for i, a, b in zip(
                         ch.taxon_id, ch['class'].fillna('absent'), ch[f'class{suf}'].fillna('absent'))) or "none"))
    lines.append("")
(T / "sensitivity_summary.md").write_text("\n".join(lines))
print("\n".join(lines))
print(ver[["taxon", "evidence_tags", "contamination_risk"]].to_string())
