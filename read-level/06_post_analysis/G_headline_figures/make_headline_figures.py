#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_headline_figures.py
# Purpose: genus atlas figures with the contamination-flagged human-associated
#          genera REMOVED (decision of 2026-10-17: remove, do not grey out).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/G_headline_figures" && python make_headline_figures.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/G_headline_figures/make_headline_figures.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_headline_figures.py - genus atlas figures with the contamination-flagged
human-associated genera REMOVED (decision of 2026-10-17: remove, do not grey out).

Removed set: the 34 genera that the T4 battery rated high or moderate contamination
risk (C_contam_misassign/tables/t4_verdicts.tsv: human skin, oral and gut genera).
Genera flagged moderate only by the decontam/batch screen (e.g. Acinetobacter,
Stenotrophomonas, Leclercia) are NOT removed; they keep the atlas's own grey flag.

Removing taxa shrinks every sample's denominator, so the atlas is recomputed with
C_contam_misassign/scripts/sensitivity.py (same rule as make_atlas.py v5; Kaiju's own
rule held fixed), then drawn with the unchanged plotting functions of
atlas/make_atlas.py and atlas/make_bubble.py. Nothing in atlas/ is modified.

Genus rank only: the contamination verdicts are per genus.

Run (slurm):  ~/miniforge3/envs/cancer/bin/python make_headline_figures.py
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
AN = HERE.parent
ROOT = AN.parent
C = AN / "C_contam_misassign"
sys.path.insert(0, str(C / "scripts"))
sys.path.insert(0, str(ROOT / "atlas"))
sys.dont_write_bytecode = True
import sensitivity as SE  # noqa: E402
import make_atlas as ma  # noqa: E402
import make_bubble as mb  # noqa: E402

OUT = HERE / "figures"
TAB = HERE / "tables"
OUT.mkdir(exist_ok=True)
TAB.mkdir(exist_ok=True)

ver = pd.read_csv(C / "tables/t4_verdicts.tsv", sep="\t")
remove = frozenset(ver[ver.contamination_risk.isin(["high", "moderate"])].taxon_id)
atlas0 = pd.read_csv(ROOT / "atlas/tables/atlas_genus.tsv", sep="\t")
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t")

# Gate: with nothing removed the recomputation must reproduce the published atlas.
a_chk, _ = SE.atlas(g, s, frozenset())
chk = atlas0[["tissue", "taxon_id", "n_detected"]].merge(a_chk[["tissue", "taxon_id", "n_detected"]],
                                                         on=["tissue", "taxon_id"], how="outer")
assert (chk.n_detected_x.fillna(-1) == chk.n_detected_y.fillna(-1)).all(), "recomputation != atlas"

a2, det = SE.atlas(g, s, remove)

# Atlas frame for the plotting code: published rows of retained taxa, with the
# recomputed numbers swapped in. Taxa that only appear after removal are rare
# (none reaches the drawn top lists) and are listed in the removal table.
keep = atlas0[~atlas0.taxon_id.isin(remove)].drop(
    columns=["n_detected", "prevalence", "mean_rel_abundance", "prevalence_ci95_low",
             "prevalence_ci95_high", "median_rel_abundance_when_detected", "class"])
new = a2.rename(columns={"ci_low": "prevalence_ci95_low", "ci_high": "prevalence_ci95_high",
                         "median_rel_when_detected": "median_rel_abundance_when_detected"})
atlas = keep.merge(new.drop(columns=["n_samples"]), on=["tissue", "taxon_id"], how="inner")
order = {t: i for i, t in enumerate(ma.TISSUES.values())}
atlas = atlas.sort_values(["tissue", "prevalence", "mean_rel_abundance"],
                          key=lambda c: c.map(order) if c.name == "tissue" else c,
                          ascending=[True, False, False]).reset_index(drop=True)
# make_atlas.py passes flags as "" in memory; read back from TSV they are NaN, which is truthy
atlas["flags"] = atlas["flags"].fillna("")
atlas["tissue"] = pd.Categorical(atlas.tissue, categories=list(ma.TISSUES.values()))
atlas.to_csv(TAB / "atlas_genus_no_human_contaminants.tsv", sep="\t", index=False, float_format="%.6g")

names = dict(zip(g.taxon_id, g.atlas_name)) | dict(zip(atlas0.taxon_id, atlas0.taxon_name))
removed = ver[ver.taxon_id.isin(remove)][["taxon_id", "taxon", "habitat", "contamination_risk", "verdict"]]
pub = atlas0.pivot_table(index="taxon_id", columns="tissue", values="prevalence").add_prefix("published_prev_")
removed.merge(pub, left_on="taxon_id", right_index=True, how="left").to_csv(
    TAB / "removed_genera.tsv", sep="\t", index=False, float_format="%.4f")
gained = a2[~a2.set_index(["tissue", "taxon_id"]).index.isin(atlas0.set_index(["tissue", "taxon_id"]).index)]
gained.assign(taxon_name=gained.taxon_id.map(names)).to_csv(TAB / "taxa_new_after_removal.tsv", sep="\t",
                                                            index=False, float_format="%.4f")

# --- make_atlas.py figures (heatmap, composition, tissue cards)
md = pd.read_csv(ROOT / "atlas/tables/samples.tsv", sep="\t")
sys.argv = [sys.argv[0]]
args = ma.parse_args()
ma.heatmap(atlas, md, "genus", args, OUT)
ma.composition(atlas, md, "genus", OUT)
for t in ma.TISSUES.values():
    ma.tissue_card(atlas, md, t, "genus", args, OUT)

# --- make_bubble.py figures: point it at a table folder holding the recomputed data
bt = TAB / "bubble_inputs"
bt.mkdir(exist_ok=True)
atlas.to_csv(bt / "atlas_genus.tsv", sep="\t", index=False)
md.to_csv(bt / "samples.tsv", sep="\t", index=False)
long = det[["sample_code", "taxon_id", "det", "rel"]].rename(columns={"det": "detected",
                                                                     "rel": "merged_rel_abundance"})
long.to_csv(bt / "detections_genus_long.tsv", sep="\t", index=False)
mb.TABLES, mb.FIGS = bt, OUT
r1 = mb.tissue_figure("genus")
r2, nf, nb = mb.foot_figure("genus")

print(f"removed {len(remove)} genera; tissue bubble {r1} taxa; foot bubble {r2} taxa, {nf} samples "
      f"({nb} batch left out); new-after-removal rows {len(gained)}")
