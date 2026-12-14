#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01_build_counts.py
# Purpose: Genus count tables for ALL 563 samples, defined as
#          atlas/make_atlas.py defines them.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/01_build_counts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/01_build_counts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Genus count tables for ALL 563 samples, defined as atlas/make_atlas.py defines them.

Writes data/:
  kraken_genus_long.tsv   sample_code, taxon_id, taxon_name, reads  (Kraken2 conf 0.05 clade counts)
  merged_genus_long.tsv   sample_code, taxon_id, kraken_reads, kaiju_extra_reads, kaiju_noise_reads
                          (v5 read-level merge: Kraken2 + Kaiju's extra reads; Kaiju host-noise genera removed)
  sample_depth.tsv        per sample N (genus_microbial_reads) and N_merged + metadata
"""
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from common import ROOT, DATA, KRAKEN_IN, TISSUES, ARCO_FAMILY, load_meta, parse_kraken_genus  # noqa: E402

V3 = ROOT / "verification_v3"

md = load_meta()
assert len(md) == 563, len(md)
conf = (ROOT / "results" / "provenance" / "CHOSEN_CONFIDENCE").read_text().strip()
print("CHOSEN_CONFIDENCE:", conf)

rows = []
for s in md.sample_code:
    for tid, name, n in parse_kraken_genus(KRAKEN_IN / f"{s}.kraken2.report"):
        rows.append((s, tid, name, n))
kg = pd.DataFrame(rows, columns=["sample_code", "taxon_id", "taxon_name", "reads"])
kg.to_csv(DATA / "kraken_genus_long.tsv", sep="\t", index=False)
N = kg.groupby("sample_code").reads.sum().reindex(md.sample_code).fillna(0).astype(int)

# ---- v5 merge (make_atlas.load_kaiju_extra, genus rank only) ----
sys.path.insert(0, str(V3 / "scripts"))
import v3common  # noqa: E402

TX = v3common.Taxonomy(V3 / "taxonomy" / (V3 / "taxonomy" / "CURRENT").read_text().strip())
kn = pd.read_csv(V3 / "tables" / "kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
noisy = set(kn[kn.kaiju_host_noise_call == "compatible_with_host_noise"].taxid)
e = pd.read_csv(V3 / "units" / "kaiju_extra_counts.tsv", sep="\t", dtype={"taxid": str})
e = e[e["sample"].isin(md.sample_code)]
microbial = {"2", "2157", "10239"}
gkey = {}
for t in e.taxid.unique():
    lin = TX.lineage(t)
    if not lin or microbial.isdisjoint(lin):
        gkey[t] = None
        continue
    gkey[t] = ARCO_FAMILY if ARCO_FAMILY in lin else TX.at_rank(t, "genus")
e["g"] = e.taxid.map(gkey)
e = e[e.g.notna()]
e["noise"] = e.g.isin(noisy)
x = e.groupby(["sample", "g", "noise"], as_index=False).reads.sum()
# current id -> Kraken2 DB id (make_atlas.kraken_id_map over genus ids)
m = {}
for t in kg.taxon_id.unique():
    cur = ARCO_FAMILY if str(t) == ARCO_FAMILY else TX.resolve(str(t))
    if cur:
        m.setdefault(cur, set()).add(int(t))


def to_k(cur):
    ids = m.get(cur)
    return int(cur) if not ids or int(cur) in ids else min(ids)


x["taxon_id"] = [to_k(c) for c in x.g]
x["kaiju_extra_reads"] = np.where(x.noise, 0, x.reads)
x["kaiju_noise_reads"] = np.where(x.noise, x.reads, 0)
x = x.rename(columns={"sample": "sample_code"}).groupby(["sample_code", "taxon_id"], as_index=False)[
    ["kaiju_extra_reads", "kaiju_noise_reads"]].sum()
names = kg.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name.to_dict()
mg = kg.rename(columns={"reads": "kraken_reads"}).merge(x, on=["sample_code", "taxon_id"], how="outer")
mg[["kraken_reads", "kaiju_extra_reads", "kaiju_noise_reads"]] = mg[
    ["kraken_reads", "kaiju_extra_reads", "kaiju_noise_reads"]].fillna(0).astype(int)
mg["taxon_name"] = [names.get(t) or TX.name.get(str(t), str(t)) for t in mg.taxon_id]
mg["merged_reads"] = mg.kraken_reads + mg.kaiju_extra_reads
mg = mg[mg.merged_reads > 0]
mg.to_csv(DATA / "merged_genus_long.tsv", sep="\t", index=False)
Nm = mg.groupby("sample_code").merged_reads.sum().reindex(md.sample_code).fillna(0).astype(int)

dep = md[["sample_code", "individual", "disease_status", "tissue_name", "dna_prep", "country_name",
          "location_name", "sampling_year", "nonhost_pairs"]].copy()
dep["tissue"] = dep.tissue_name.map(TISSUES).fillna(dep.tissue_name)
dep["N"] = dep.sample_code.map(N).values
dep["N_merged"] = dep.sample_code.map(Nm).values
dep.to_csv(DATA / "sample_depth.tsv", sep="\t", index=False)

# check against the atlas samples.tsv (462 healthy)
s = pd.read_csv(ROOT / "atlas" / "tables" / "samples.tsv", sep="\t")
c = s.merge(dep, on="sample_code")
print("atlas samples matched:", len(c), "of", len(s))
print("N mismatches vs samples.tsv genus_microbial_reads:", int((c.genus_microbial_reads != c.N).sum()))
print("N_merged mismatches vs genus_microbial_reads_merged:", int((c.genus_microbial_reads_merged != c.N_merged).sum()))
print(c.loc[c.genus_microbial_reads_merged != c.N_merged, ["sample_code", "genus_microbial_reads_merged", "N_merged"]].head())
