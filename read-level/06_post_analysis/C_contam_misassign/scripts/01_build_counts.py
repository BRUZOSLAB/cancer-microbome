#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 01_build_counts.py
# Purpose: genus counts and atlas-rule detections for ALL 563 samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/01_build_counts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/01_build_counts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""01_build_counts.py - genus counts and atlas-rule detections for ALL 563 samples.

Reuses atlas/make_atlas.py (v5) read-only: its Kraken2 report parser, the Kaiju
read-level merge (verification_v3 kaiju_extra_counts.tsv, Kaiju host-noise genera
removed), Kaiju units and per_rank() detection (union rule). Nothing is written
outside this folder (bytecode writing is disabled so atlas/ gets no __pycache__).

Step 1 (check): per_rank() on the 462 healthy samples must reproduce
atlas/tables/atlas_genus.tsv (n_detected per tissue x taxon).
Step 2: per_rank() on all 563 samples, grouped by disease x tissue.

Outputs (tables/):
  samples_all.tsv          one row per sample: metadata, depth, microbial load columns
  genus_counts_long.tsv    every (sample, genus) with >0 merged reads: kraken, kaiju_extra,
                           merged reads, merged rel. abundance, detected (atlas union rule)
  check_atlas_reproduced.txt
"""
import os
import sys
sys.dont_write_bytecode = True
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = next(p for p in (Path(os.environ.get("COCKLE_ROOT", "/scratch/ahakimzadeh/Alicia_nature_data")),
                     Path("/scratch/ahakimzadeh/Alicia_nature_data"),
                     Path("/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")) if p.is_dir())
OUT = ROOT / "analysis_20261016/C_contam_misassign/tables"
sys.path.insert(0, str(ROOT / "atlas"))
sys.argv = ["make_atlas.py"]
import make_atlas as MA  # noqa: E402

args = MA.parse_args()
md0 = pd.read_csv(MA.TABLES_IN / "sample_metadata.tsv", sep="\t")
md0 = md0[md0.analysed.astype(str).str.lower() == "true"].copy()
fc = pd.read_csv(MA.FLOWCELLS, sep="\t")
dom = fc.sort_values("reads").groupby("sample_code").tail(1).set_index("sample_code").flowcell
md0["flowcell"] = md0.sample_code.map(dom)

# Kraken2 genus/species counts for all samples (same parser as make_atlas.load)
rows = []
for s in md0.sample_code:
    inside, d0 = False, 0
    with (MA.KRAKEN_IN / f"{s}.kraken2.report").open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            depth = len(f[5]) - len(f[5].lstrip(" "))
            if inside and depth <= d0:
                inside = False
            if f[4] == MA.ARCO_FAMILY:
                inside, d0 = True, depth
                if int(f[1]) > 0:
                    rows.append((s, "genus", int(f[4]), MA.MERGED_NAME[int(f[4])], int(f[1])))
                continue
            if inside and f[3] == "G":
                continue
            if f[3] in ("G", "S") and f[4] not in MA.HOST_ARTEFACT and int(f[1]) > 0:
                rows.append((s, "genus" if f[3] == "G" else "species", int(f[4]), f[5].strip(), int(f[1])))
counts = pd.DataFrame(rows, columns=["sample_code", "rank", "taxon_id", "taxon_name", "reads"])

conf_all = MA.load_confirmation(md0)


def run(md):
    extra = MA.load_kaiju_extra(md, counts, args)
    kaiju = MA.load_kaiju(md, counts, args)
    c = counts[counts.sample_code.isin(md.sample_code)]
    return MA.per_rank(c, md, "genus", args.genus_min_ra, args, conf_all, kaiju, extra), extra


# ---- step 1: reproduce the atlas on the healthy samples
mdh = md0[(md0.disease_status == "healthy") & md0.tissue_name.isin(MA.TISSUES)].copy()
mdh["tissue"] = mdh.tissue_name.map(MA.TISSUES)
(atl_h, *_), _ = run(mdh)
ref = pd.read_csv(ROOT / "atlas/tables/atlas_genus.tsv", sep="\t")
a = atl_h[["tissue", "taxon_id", "n_detected"]].astype({"tissue": str})
m = ref[["tissue", "taxon_id", "n_detected"]].merge(a, on=["tissue", "taxon_id"], how="outer",
                                                     suffixes=("_atlas", "_rebuilt"))
diff = m[m.n_detected_atlas != m.n_detected_rebuilt]
(OUT / "check_atlas_reproduced.txt").write_text(
    f"atlas_genus.tsv rows: {len(ref)}; rebuilt rows: {len(a)}; rows differing in n_detected: {len(diff)}\n"
    + diff.to_string() + "\n")
print("atlas reproduced; differing rows:", len(diff))

# ---- step 2: all 563 samples
md = md0.copy()
grp = {"healthy": "healthy", "tumor": "tumour", "matched host": "host", "unmatched host": "host"}
md["group"] = md.disease_status.map(grp)
md["tissue"] = md.group + "_" + md.tissue_name.str.replace(" muscle", "", regex=False)
(atl, mat, per_sample, tr, long), extra = run(md)

# full sample x genus counts (kraken + kaiju extra), not only candidate records
kg = counts[counts["rank"] == "genus"][["sample_code", "taxon_id", "taxon_name", "reads"]]
ex = extra[extra["rank"] == "genus"][["sample_code", "taxon_id", "kaiju_extra_reads", "extra_name"]]
full = kg.merge(ex, on=["sample_code", "taxon_id"], how="outer")
full["kraken_reads"] = full.reads.fillna(0).astype(int)
full["kaiju_extra_reads"] = full.kaiju_extra_reads.fillna(0).astype(int)
full["taxon_name"] = full.taxon_name.fillna(full.extra_name)
full["merged_reads"] = full.kraken_reads + full.kaiju_extra_reads
N_k = kg.groupby("sample_code").reads.sum()
N_m = full.groupby("sample_code").merged_reads.sum()
full["kraken_rel"] = full.kraken_reads / full.sample_code.map(N_k)
full["merged_rel"] = full.merged_reads / full.sample_code.map(N_m)
det = long[long.detected][["sample_code", "taxon_id", "detected_by"]]
full = full.merge(det, on=["sample_code", "taxon_id"], how="left")
full["detected"] = full.detected_by.notna()
full["detected_by"] = full.detected_by.fillna("")
names = {}
names.update(dict(zip(ref.taxon_id, ref.taxon_name)))
full["atlas_name"] = full.taxon_id.map(names).fillna(full.taxon_name)
full = full[full.merged_reads > 0]
full[["sample_code", "taxon_id", "taxon_name", "atlas_name", "kraken_reads", "kaiju_extra_reads", "merged_reads",
      "kraken_rel", "merged_rel", "detected", "detected_by"]].to_csv(OUT / "genus_counts_long.tsv", sep="\t",
                                                                      index=False)
# sample table
raw = {}
for s in md.sample_code:
    j = json.load(open(ROOT / f"results/01_trimmed/{s}.fastp.json"))
    raw[s] = j["summary"]["before_filtering"]["total_reads"] // 2
pairs = pd.read_csv(ROOT / "results/10_pairs/pairs.tsv", sep="\t")
tier = {**dict(zip(pairs.tumour_code, pairs.tier)), **dict(zip(pairs.host_code, pairs.tier))}
st = md[["sample_code", "group", "disease_status", "tissue_name", "tissue", "dna_prep", "country_name",
         "location_name", "sampling_year", "individual", "flowcell", "nonhost_pairs"]].copy()
st["pair_tier"] = st.sample_code.map(tier).astype("Int64")
st["raw_pairs"] = st.sample_code.map(raw)
st["N_kraken"] = st.sample_code.map(N_k).fillna(0).astype(int)
st["N_merged"] = st.sample_code.map(N_m).fillna(0).astype(int)
st["load_per_M_raw"] = st.N_merged / st.raw_pairs * 1e6           # microbial reads per million sequenced pairs
st["load_frac_nonhost"] = st.N_merged / st.nonhost_pairs           # microbial share of non-host pairs
st["n_genera_detected"] = st.sample_code.map(full[full.detected].groupby("sample_code").size()).fillna(0).astype(int)
st.to_csv(OUT / "samples_all.tsv", sep="\t", index=False)
atl.to_csv(OUT / "atlas_genus_allgroups.tsv", sep="\t", index=False)
print("samples", len(st), "genus rows", len(full), "detections", int(full.detected.sum()))
