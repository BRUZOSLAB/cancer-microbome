#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_mantle_country.py
# Purpose: healthy mantle (17 samples) by country, same bubble style as
#          bubble_tissue_status.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_mantle_country.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_mantle_country.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_mantle_country.py - healthy mantle (17 samples) by country, same bubble style as bubble_tissue_status.

Same numbers as the atlas (detected = atlas v5 rule; median relative abundance where detected).
Rows: genera detected in >= 2 of the 17 mantle samples (top 15 by detections), plus Brevundimonas and Agrobacterium.
Columns: Norway (2), Portugal (3), Spain (12), north to south. Describes only; no test (n = 2 and 3).
Status column = the foot-based status of make_fig_bubble_status.py, except Brevundimonas and Agrobacterium:
they get the measured fact only (one strain in all 26 batch-flowcell samples, 16 of them mantle; I_batch_strain/). Output: figures/bubble_mantle_country.{png,svg,tsv}.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
src = (HERE / "make_fig_bubble_status.py").read_text().split("# country map")[0]   # definitions only, no figures
exec(compile(src, "make_fig_bubble_status.py", "exec"))

d = pd.read_csv(mb.TABLES / "detections_genus_long.tsv", sep="\t")
man = md[md.tissue == "mantle"]
cols = [c for c in mb.NORTH_TO_SOUTH if c in set(man.country_name)]
n = man.groupby("country_name").size()
det = d[d.detected & d.sample_code.isin(man.sample_code)].merge(man[["sample_code", "country_name"]], on="sample_code")
g = det.groupby(["taxon_id", "country_name"]).agg(k=("sample_code", "size"), med=("merged_rel_abundance", "median")).reset_index()
g["prev"] = g.k / g.country_name.map(n)
prev = g.pivot(index="taxon_id", columns="country_name", values="prev").reindex(columns=cols).fillna(0)
ra = g.pivot(index="taxon_id", columns="country_name", values="med").reindex(columns=cols)
ks = g.pivot(index="taxon_id", columns="country_name", values="k").reindex(columns=cols).fillna(0)
tot = det.groupby("taxon_id").size().sort_values(ascending=False)
nm = {v: k for k, v in names.items()}
pick = list(tot[tot >= 2].head(15).index)
for gname in ("Brevundimonas", "Agrobacterium"):
    if nm[gname] not in pick:
        pick.append(nm[gname])
groups = mb.order_rows(pick, prev.loc[pick])
nb = int(man.flowcell.isin(ma.BATCH_FLOWCELLS).sum())
notes = [f"Healthy mantle, {len(man)} samples, all native, one site-year per country (Norway 2017, Portugal 2017, Spain 2018).",
         f"{nb} of {len(man)} are on the three batch flowcells (all of Norway and Portugal; 11 of 12 Spain), so country is mixed with batch.",
         "Descriptive only: Norway (2) and Portugal (3) are too small to test. Status comes from foot samples."]
BATCH_STRAIN = {nm["Brevundimonas"], nm["Agrobacterium"]}
def status(t):
    return "same strain on batch flowcells" if t in BATCH_STRAIN else label(t)
draw(prev, ra, [f"{c} ({n[c]})" for c in cols], groups, set(), [], HERE / "figures/bubble_mantle_country", 19, status=status)
ni = pd.DataFrame({c: n[c] for c in cols}, index=pick)
long_table(ks.loc[pick], ni, ra.loc[pick], HERE / "figures/bubble_mantle_country.tsv")
print(len(pick), "genera;", n.to_dict())
