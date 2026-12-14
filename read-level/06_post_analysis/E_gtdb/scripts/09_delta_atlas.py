#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 09_delta_atlas.py
# Purpose: T8(c): detection with and without the GTDB rescue, all 563 samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/09_delta_atlas.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/09_delta_atlas.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""09_delta_atlas.py - T8(c): detection with and without the GTDB rescue, all 563 samples.

Rule (atlas/make_atlas.py): >= 10 reads AND >= 1% of the sample's genus-resolved reads.
Variants (see 08_rescue_counts.py):
  V0   std16 counts, std16 denominator                         (Kraken2-only line)
  V1   std16 + GTDB rescue, merged denominator                 (the rescue, single rule)
  V1u  V0 rule OR V1 rule                                      (union, as atlas v5 does)
  V5u  std16 rule OR Kaiju-unit rule (non-host-noise) OR V5 merged rule   (= atlas v5)
  V5Gu std16 rule OR Kaiju-unit rule OR V5G merged rule        (atlas v5 + rescue)
Validation: V5u n_detected for the 462 healthy samples must reproduce atlas_genus.tsv.
Negative control: GTDB calls on 2 M pure-cockle assembly fragments and on 2.2 M real
escaped cockle pairs (std16-classified pairs NOT removed: these sets are all host).
Per genus: host rate = max(escaped calls, 3) / 2.2 M; per rescued detection
ratio = gtdb_rescue reads / (rate x the sample's std16-unclassified pairs).
A rescued genus is accepted only if (i) its rescue-only detections recur in >= 3 samples
from >= 2 sites, and (ii) >= 50% of them sit > 10x above the host rate.
"""
import glob
import gzip
import os
from collections import Counter

import numpy as np
import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
E = f"{ROOT}/analysis_20261016/E_gtdb"
V = f"{ROOT}/verification_v3"
DB = f"{E}/db/k2_gtdb_r226_20250609"
KG = f"{E}/rescue/k2gtdb"
ARCO = "2808963"
MINR, MINRA = 10, 0.01

meta = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t", dtype=str)
meta = meta[["sample_code", "disease_status", "tissue_name", "dna_prep", "location_name"]]
gate = pd.read_csv(f"{E}/gate/gate_per_sample.tsv", sep="\t")[["sample_code", "U"]]
cnt = pd.concat([pd.read_csv(f, sep="\t", dtype={"key": str}) for f in sorted(glob.glob(f"{E}/rescue/counts/*.tsv.gz"))
                 if not f.endswith(".xtab.tsv.gz")])
XT = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in sorted(glob.glob(f"{E}/rescue/counts/*.xtab.tsv.gz"))])
XT["reads"] = XT.reads.astype(int)
cnt = cnt.merge(gate, on="sample_code", how="left")
# 34 human-associated contaminant genera (G_headline_figures/tables/removed_genera.tsv): the atlas
# greys them (not removed). They stay in every count and carry a flag; a sensitivity row leaves them out.
RM = pd.read_csv(f"{ROOT}/analysis_20261016/G_headline_figures/tables/removed_genera.tsv", sep="\t", dtype=str)
REMOVED = set(RM.taxon_id)

# names
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()
name = {}
with open(f"{TAXDIR}/names.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        if f[3].startswith("scientific name"):
            name[f[0]] = f[1]
name[ARCO] = "Arcobacteraceae"
cnt["taxon_name"] = [k[5:] + " (GTDB-only)" if k.startswith("gtdb:") else name.get(k, k) for k in cnt.key]

# negative control: GTDB genus per call, keyed as the rescue
gpar, grank, gname = {}, {}, {}
with open(f"{DB}/ktaxonomy.tsv") as fh:
    for line in fh:
        f = [x.strip() for x in line.split("|")]
        gpar[f[0]], grank[f[0]], gname[f[0]] = f[1], f[2], f[4]
g2n = pd.read_csv(f"{E}/naming/gtdb_to_ncbi_genus.tsv", sep="\t", dtype=str).fillna("")
GKEY = {gg: (nt if nt else f"gtdb:{gg}") for gg, nt in zip(g2n.gtdb_genus, g2n.ncbi_genus_taxid)}


def gkey(t):
    x, key = t, None
    while x in gpar and x != "1":
        if grank[x] == "F" and gname[x] == "Arcobacteraceae":
            return ARCO
        if grank[x] == "G" and key is None:
            key = GKEY.get(gname[x], f"gtdb:{gname[x]}")
        x = gpar[x]
    return key


neg = {}
negsum = []
for setname, n_in in (("frags", 2_000_000), ("escaped", 2_200_000)):
    c, ncls = Counter(), 0
    with gzip.open(f"{KG}/negctl_{setname}.C.tsv.gz", "rt") as fh:
        for line in fh:
            ncls += 1
            k = gkey(line.rstrip("\n").split("\t")[1])
            if k:
                c[k] += 1
    neg[setname] = c
    negsum.append(dict(set=setname, input=n_in, gtdb_classified=ncls, gtdb_genus_resolved=sum(c.values()),
                       classified_pct=100 * ncls / n_in, genus_pct=100 * sum(c.values()) / n_in,
                       top_genera="; ".join(f"{name.get(k, k)}:{n}" for k, n in c.most_common(10))))
pd.DataFrame(negsum).to_csv(f"{E}/rescue/negative_control_summary.tsv", sep="\t", index=False)
negg = pd.DataFrame({"key": sorted(set(neg["frags"]) | set(neg["escaped"]))})
negg["frags_calls"] = negg.key.map(neg["frags"]).fillna(0).astype(int)
negg["escaped_calls"] = negg.key.map(neg["escaped"]).fillna(0).astype(int)
negg["taxon_name"] = [k[5:] + " (GTDB-only)" if k.startswith("gtdb:") else name.get(k, k) for k in negg.key]
negg.sort_values("escaped_calls", ascending=False).to_csv(f"{E}/rescue/negative_control_genera.tsv", sep="\t", index=False)
rate = {k: max(neg["escaped"].get(k, 0), 3) / 2_200_000 for k in cnt.key.unique()}
cnt["host_ratio"] = cnt.gtdb_rescue / (cnt.key.map(rate) * cnt.U)

# GTDB host-noise genera, as 09_kaiju_host_noise.py does for Kaiju: called on the escaped cockle
# reads AND fewer than half of the samples with >= 10 rescued reads sit > 10x above the host rate.
# Their GTDB rescue reads leave counts and denominators (as v5 drops Kaiju host-noise reads).
hr = cnt[cnt.gtdb_rescue >= 10].groupby("key").host_ratio.apply(lambda r: float((r > 10).mean()))
GNOISE = {k for k, sh in hr.items() if neg["escaped"].get(k, 0) > 0 and sh < 0.5}
cnt["gtdb_host_noise_genus"] = cnt.key.isin(GNOISE)
cnt["gtdb_noise_removed"] = np.where(cnt.gtdb_host_noise_genus, cnt.gtdb_rescue, 0)
cnt["gtdb_rescue_raw"] = cnt.gtdb_rescue
cnt.loc[cnt.gtdb_host_noise_genus, "gtdb_rescue"] = 0
# pairs whose GTDB call was a host-noise genus fall back to their Kaiju credible call (V5G)
fb = XT[XT.gtdb_key.isin(GNOISE)].groupby(["sample_code", "kaiju_key"]).reads.sum().rename("kaiju_fallback")
cnt = cnt.merge(fb.reset_index().rename(columns={"kaiju_key": "key"}), on=["sample_code", "key"], how="outer")
for c in cnt.columns.difference(["sample_code", "key", "taxon_name"]):
    if cnt[c].dtype != object:
        cnt[c] = cnt[c].fillna(0)
cnt["U"] = cnt.groupby("sample_code").U.transform("max")
cnt["gtdb_host_noise_genus"] = cnt.key.isin(GNOISE)
cnt["kaiju_after_gtdb"] = cnt.kaiju_after_gtdb + cnt.kaiju_fallback
pd.DataFrame({"key": sorted(GNOISE), "taxon_name": [name.get(k, k) for k in sorted(GNOISE)],
              "escaped_calls": [neg["escaped"].get(k, 0) for k in sorted(GNOISE)],
              "share_samples_gt10x": [hr[k] for k in sorted(GNOISE)]}).to_csv(
    f"{E}/rescue/gtdb_host_noise_genera.tsv", sep="\t", index=False)
cnt["V0"] = cnt.std16
cnt["V1"] = cnt.std16 + cnt.gtdb_rescue
cnt["V5"] = cnt.std16 + cnt.kaiju_extra
cnt["V5G"] = cnt.std16 + cnt.gtdb_rescue + cnt.kaiju_after_gtdb
for v in ("V0", "V1", "V5", "V5G"):
    den = cnt.groupby("sample_code")[v].transform("sum")
    cnt[f"{v}_ra"] = (cnt[v] / den.where(den > 0)).fillna(0)
    cnt[f"{v}_rule"] = (cnt[v] >= MINR) & (cnt[f"{v}_ra"] >= MINRA)

# Kaiju-unit leg of atlas v5 (Kaiju's own rule on all its calls), host-noise genera out
hn = pd.read_csv(f"{V}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
noise = set(hn.loc[hn.kaiju_host_noise_call == "compatible_with_host_noise", "taxid"])
ku = pd.read_csv(f"{V}/units/kaiju_units.tsv", sep="\t", dtype={"taxid": str})
ku = ku[(ku["rank"] == "genus") & ~ku.taxid.isin(noise)]
kset = set(zip(ku["sample"], ku.taxid))
cnt["kaiju_rule"] = [(s, k) in kset for s, k in zip(cnt.sample_code, cnt.key)]
miss = kset - set(zip(cnt.sample_code, cnt.key))
if miss:   # Kaiju unit with no count row (should not happen); add as rows
    add = pd.DataFrame([dict(sample_code=s, key=k, kaiju_rule=True) for s, k in miss])
    cnt = pd.concat([cnt, add], ignore_index=True)
    cnt[cnt.columns.difference(["sample_code", "key", "taxon_name"])] = cnt[cnt.columns.difference(["sample_code", "key", "taxon_name"])].fillna(0)
for c in ("V0_rule", "V1_rule", "V5_rule", "V5G_rule", "kaiju_rule"):
    cnt[c] = cnt[c].astype(bool)
cnt["V1u"] = cnt.V0_rule | cnt.V1_rule
cnt["V5u"] = cnt.V0_rule | cnt.kaiju_rule | cnt.V5_rule
cnt["V5Gu"] = cnt.V0_rule | cnt.kaiju_rule | cnt.V5G_rule
cnt = cnt.merge(meta, on="sample_code", how="left")
cnt["removed_human_contaminant"] = cnt.key.isin(REMOVED)
cnt["taxon_name"] = [k[5:] + " (GTDB-only)" if k.startswith("gtdb:") else name.get(k, k) for k in cnt.key]

# per-sample detection table (long, detected anywhere)
keep = cnt[cnt[["V0_rule", "V1_rule", "V1u", "V5u", "V5Gu"]].any(axis=1)]
keep.to_csv(f"{E}/rescue/detections_genus_long_rescue.tsv.gz", sep="\t", index=False, float_format="%.5g")

# validation against the atlas (462 healthy, v5)
atl = pd.read_csv(f"{ROOT}/atlas/tables/atlas_genus.tsv", sep="\t", dtype={"taxon_id": str})
tmap = {"foot": "foot", "mantle": "mantle", "haemolymph": "haemolymph", "none": "unassigned"}
h = cnt[cnt.disease_status == "healthy"].copy()
h["tissue"] = h.tissue_name.map(tmap)
mine = h[h.V5u].groupby(["tissue", "key"]).size().rename("n_V5u").reset_index()
val = atl[["tissue", "taxon_id", "taxon_name", "n_detected"]].merge(
    mine, left_on=["tissue", "taxon_id"], right_on=["tissue", "key"], how="outer")
val["n_detected"] = val.n_detected.fillna(0)
val["n_V5u"] = val.n_V5u.fillna(0)
val["diff"] = val.n_V5u - val.n_detected
val.to_csv(f"{E}/rescue/validation_v5_vs_atlas.tsv", sep="\t", index=False)

# delta atlas: group x genus, all variants
groups = ["disease_status", "tissue_name", "dna_prep"]
ns = meta.groupby(groups).size().rename("n_samples")


def rescue_only(g, base, new):
    x = g[g[new] & ~g[base]]
    return pd.Series(dict(n=len(x), n_sites=x.location_name.nunique(),
                          n_gt10x=int((x.host_ratio > 10).sum())))


agg = cnt.groupby(groups + ["key", "taxon_name"]).agg(
    n_V0=("V0_rule", "sum"), n_V1=("V1_rule", "sum"), n_V1u=("V1u", "sum"),
    n_V5u=("V5u", "sum"), n_V5Gu=("V5Gu", "sum"),
    sum_std16=("std16", "sum"), sum_gtdb_rescue=("gtdb_rescue", "sum"), sum_gtdb_noise_removed=("gtdb_noise_removed", "sum"),
    sum_gtdb_rescue_new=("gtdb_rescue_new", "sum"), sum_kaiju_extra=("kaiju_extra", "sum"),
    median_ra_V0=("V0_ra", lambda s: float(np.median(s[s > 0])) if (s > 0).any() else 0.0),
    median_ra_V1=("V1_ra", lambda s: float(np.median(s[s > 0])) if (s > 0).any() else 0.0),
).reset_index()
agg = agg.merge(ns.reset_index(), on=groups)
agg["removed_human_contaminant"] = agg.key.isin(REMOVED)
agg["gtdb_host_noise_genus"] = agg.key.isin(GNOISE)
for v in ("V0", "V1", "V1u", "V5u", "V5Gu"):
    agg[f"prev_{v}"] = agg[f"n_{v}"] / agg.n_samples
agg["delta_V1_minus_V0"] = agg.n_V1 - agg.n_V0
agg["delta_V1u_minus_V0"] = agg.n_V1u - agg.n_V0
agg["delta_V5Gu_minus_V5u"] = agg.n_V5Gu - agg.n_V5u
agg["lost_V1_vs_V0"] = cnt.groupby(groups + ["key"]).apply(lambda g: int((g.V0_rule & ~g.V1_rule).sum())).reindex(
    pd.MultiIndex.from_frame(agg[groups + ["key"]])).values
ro = cnt.groupby("key").apply(lambda g: rescue_only(g, "V0_rule", "V1u")).reset_index()
ro.columns = ["key", "rescue_only_n_all563", "rescue_only_sites", "rescue_only_gt10x_host"]
ro5 = cnt.groupby("key").apply(lambda g: rescue_only(g, "V5u", "V5Gu")).reset_index()
ro5.columns = ["key", "rescue_only_vs_v5_n_all563", "rescue_only_vs_v5_sites", "rescue_only_vs_v5_gt10x_host"]
agg = agg.merge(ro, on="key", how="left").merge(ro5, on="key", how="left")


def verdict(r):
    if r.gtdb_host_noise_genus:
        return "rescue_reads_host_noise_removed"
    if r.rescue_only_n_all563 == 0:
        return "no_rescue_only_detection"
    ok_rec = r.rescue_only_n_all563 >= 3 and r.rescue_only_sites >= 2
    ok_host = r.rescue_only_gt10x_host >= 0.5 * r.rescue_only_n_all563
    if ok_rec and ok_host:
        return "rescued_recurrent_above_host"
    if not ok_rec:
        return "rescued_not_recurrent"
    return "rescued_host_noise_compatible"


agg["rescue_verdict"] = agg.apply(verdict, axis=1)
agg = agg[(agg[["n_V0", "n_V1", "n_V1u", "n_V5u", "n_V5Gu"]].sum(axis=1)) > 0]
agg.sort_values(groups + ["n_V1u"], ascending=[True, True, True, False]).to_csv(
    f"{E}/atlas_genus_delta_gtdb_rescue.tsv", sep="\t", index=False, float_format="%.4g")

# summaries
# denominators keep every read (the rule uses them); detections counted with and without the 34 flagged genera
den = cnt.groupby("sample_code").agg(den_V0=("V0", "sum"), den_V1=("V1", "sum"), den_V5=("V5", "sum"),
                                     den_V5G=("V5G", "sum"), gtdb_noise_removed=("gtdb_noise_removed", "sum"),
                                     U=("U", "max"))
dcols = dict(det_V0=("V0_rule", "sum"), det_V1=("V1_rule", "sum"), det_V1u=("V1u", "sum"),
             det_V5u=("V5u", "sum"), det_V5Gu=("V5Gu", "sum"))
det = cnt.groupby("sample_code").agg(**dcols)
det34 = cnt[~cnt.removed_human_contaminant].groupby("sample_code").agg(**dcols).add_suffix("_wo34")
smp = den.join(det).join(det34).fillna(0).reset_index().merge(meta, on="sample_code")
smp["den_shift_V1_over_V0"] = smp.den_V1 / smp.den_V0.where(smp.den_V0 > 0)
smp.to_csv(f"{E}/rescue/rescue_denominators_per_sample.tsv", sep="\t", index=False, float_format="%.5g")
gsum = smp.groupby(groups).agg(n=("sample_code", "size"), median_den_V0=("den_V0", "median"),
                               median_den_V1=("den_V1", "median"), median_shift=("den_shift_V1_over_V0", "median"),
                               det_V0=("det_V0", "sum"), det_V1=("det_V1", "sum"), det_V1u=("det_V1u", "sum"),
                               det_V5u=("det_V5u", "sum"), det_V5Gu=("det_V5Gu", "sum"),
                               det_V0_wo34=("det_V0_wo34", "sum"), det_V1u_wo34=("det_V1u_wo34", "sum"),
                               det_V5u_wo34=("det_V5u_wo34", "sum"), det_V5Gu_wo34=("det_V5Gu_wo34", "sum")).reset_index()
gsum.to_csv(f"{E}/rescue/rescue_summary_by_group.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(pd.DataFrame(negsum).drop(columns="top_genera").to_string())
print(gsum.to_string())
print("validation |diff|>0 rows:", int((val["diff"] != 0).sum()), "of", len(val))
v = agg.drop_duplicates("key")
print("verdicts without the 34 flagged genera:")
print(v[~v.removed_human_contaminant].rescue_verdict.value_counts())
print(v.rescue_verdict.value_counts())
print(v[v.rescue_verdict == "rescued_recurrent_above_host"].sort_values("rescue_only_n_all563", ascending=False)[
    ["taxon_name", "rescue_only_n_all563", "rescue_only_sites", "rescue_only_gt10x_host"]].head(40).to_string())
