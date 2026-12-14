#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 07_stats.py
# Purpose: T10/T11: detection rule, BLAST verdicts, prevalence with Wilson +
#          cluster-bootstrap intervals.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/07_stats.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/07_stats.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T10/T11: detection rule, BLAST verdicts, prevalence with Wilson + cluster-bootstrap intervals.

Detection rule (atlas logic translated to a targeted panel):
  rule_10reads : >= 10 read pairs pass the stringent filter (05_aggregate.py)
  rule_1pct    : pairs >= 1% of (N + pairs), N = the sample's genus-resolved microbial reads
                 (atlas samples.tsv genus_microbial_reads; else metadata microbial_pairs_bracken;
                 else Kraken2 bacteria+archaea pairs). I.e. the target is scored as if it were one
                 more genus added to the atlas denominator.
  detected_atlas_rule = rule_10reads AND rule_1pct   (primary, as in the atlas)
  detected_10reads    = rule_10reads alone            (sensitivity: the 1% clause is a
                         microbial-composition clause and is very strict for eukaryotes)
  supported = detected_10reads AND BLAST verdict not 'contradicted' AND >= 3 distinct 10-kb bins
             (genome refs) or >= 2 distinct reference sequences/positions (rRNA refs)
Intervals: Wilson 95% (independent animals) and a cluster bootstrap over location_name
(2,000 resamples of locations within the stratum, percentile 95%). For k = 0 the bootstrap is
degenerate, so the cluster-conservative bound is the Wilson upper bound with n = number of
locations (i.e. as if every animal at a location were one observation, ICC = 1).
"""
import os
import numpy as np
import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
F = f"{ROOT}/analysis_20261016/F_parasite_viral"
rng = np.random.default_rng(20261016)
B = 2000

md = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t")
atlas = pd.read_csv(f"{ROOT}/atlas/tables/samples.tsv", sep="\t")[["sample_code", "genus_microbial_reads"]]
vf = pd.read_csv(f"{F}/viral_fraction_per_sample.tsv", sep="\t")[["sample_code", "k2_bacteria", "k2_archaea"]]
md = md.merge(atlas, on="sample_code", how="left").merge(vf, on="sample_code", how="left")
md["N_microbial"] = md.genus_microbial_reads
md["N_source"] = np.where(md.N_microbial.notna(), "atlas genus_microbial_reads", "")
m2 = md.N_microbial.isna() & md.microbial_pairs_bracken.notna()
md.loc[m2, "N_microbial"] = md.loc[m2, "microbial_pairs_bracken"]
md.loc[m2, "N_source"] = "metadata microbial_pairs_bracken"
m3 = md.N_microbial.isna()
md.loc[m3, "N_microbial"] = md.loc[m3, "k2_bacteria"] + md.loc[m3, "k2_archaea"]
md.loc[m3, "N_source"] = "kraken2 bacteria+archaea"

c = pd.read_csv(f"{F}/per_sample_counts.tsv", sep="\t")
c = c.merge(md[["sample_code", "disease_status", "tissue_name", "dna_prep", "country_name", "location_name",
                "individual", "nonhost_pairs", "N_microbial", "N_source"]], on="sample_code")

bv = f"{F}/blast/blast_verdicts.tsv"
if os.path.exists(bv):
    v = pd.read_csv(bv, sep="\t")
    c = c.merge(v, on=["sample_code", "group"], how="left")
for col in ["n_blasted", "n_confirmed", "n_consistent_nohit", "n_contradicted", "n_mixed", "n_weak_other"]:
    if col not in c:
        c[col] = 0
    c[col] = c[col].fillna(0).astype(int)

c["pairs"] = c.pairs.fillna(0).astype(int)
# virus genomes were tagged as non-genome refs in 05_aggregate.py; they are genomes
c.loc[c.group.isin(["BiIV1", "OsHV-1"]), "pairs_rrna_refs_only"] = 0
c["pairs_per_million"] = c.pairs / c.nonhost_pairs * 1e6
c["rule_10reads"] = c.pairs >= 10
c["rule_1pct"] = c.pairs >= 0.01 * (c.N_microbial + c.pairs)
c["detected_atlas_rule"] = c.rule_10reads & c.rule_1pct
c["detected_10reads"] = c.rule_10reads
c["blast_verdict"] = np.select(
    [c.n_blasted == 0, c.n_contradicted > 0.5 * c.n_blasted, c.n_confirmed > 0],
    ["not_blasted", "contradicted", "confirmed"], "consistent_no_nt_hit")
breadth_ok = (c.distinct_10kb_bins.fillna(0) >= 3) | ((c.pairs_rrna_refs_only.fillna(0) == c.pairs) & (c.distinct_contigs.fillna(0) >= 1) & (c.pairs >= 10))
# pairs after removing the BLAST-contradicted share (e.g. Microviridae contigs inside the
# H. nelsoni assembly, a Fusobacteria contig inside the B. ostreae assembly)
c["pairs_adj"] = np.where(c.n_blasted > 0, np.round(c.pairs * (1 - c.n_contradicted / c.n_blasted.clip(lower=1))), c.pairs).astype(int)
c["supported"] = (c.pairs_adj >= 10) & (c.blast_verdict != "contradicted") & breadth_ok
c["blast_confirmed"] = c.supported & (c.n_confirmed >= 1)
c.to_csv(f"{F}/parasite_screen_per_sample.tsv", sep="\t", index=False)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, centre - half), min(1.0, centre + half))


def cluster_boot(x, cl):
    k = x.sum()
    if k == 0 or k == len(x):
        return (np.nan, np.nan)
    df = pd.DataFrame(dict(x=x.values, cl=cl.values))
    agg = df.groupby("cl").x.agg(["sum", "count"])
    s, n = agg["sum"].values, agg["count"].values
    idx = rng.integers(0, len(agg), size=(B, len(agg)))
    p = s[idx].sum(1) / n[idx].sum(1)
    return tuple(np.quantile(p, [0.025, 0.975]))


def icc_anova(x, cl):
    """One-way ANOVA ICC for a binary outcome (Fleiss); NaN when undefined."""
    df = pd.DataFrame(dict(x=x.values.astype(float), cl=cl.values))
    g = df.groupby("cl").x
    k, N = g.ngroups, len(df)
    if k < 2 or N - k < 1 or df.x.sum() == 0:
        return np.nan
    ni = g.size().values
    msb = (ni * (g.mean().values - df.x.mean()) ** 2).sum() / (k - 1)
    msw = ((df.x - g.transform("mean")) ** 2).sum() / (N - k)
    n0 = (N - (ni ** 2).sum() / N) / (k - 1)
    return (msb - msw) / (msb + (n0 - 1) * msw) if (msb + (n0 - 1) * msw) > 0 else np.nan


strata = [("tissue x disease x prep", ["disease_status", "tissue_name", "dna_prep"]),
          ("disease", ["disease_status"]), ("prep", ["dna_prep"]), ("all", [])]
rows = []
for g, cg in c.groupby("group"):
    for lab, keys in strata:
        it = cg.groupby(keys) if keys else [((), cg)]
        for key, x in it:
            key = key if isinstance(key, tuple) else (key,)
            d = dict(zip(keys, key))
            n, nloc = len(x), x.location_name.nunique()
            r = dict(target=g, stratification=lab, disease_status=d.get("disease_status", "all"),
                     tissue_name=d.get("tissue_name", "all"), dna_prep=d.get("dna_prep", "all"),
                     n_samples=n, n_locations=nloc, total_pairs=int(x.pairs.sum()),
                     n_with_any_pair=int((x.pairs > 0).sum()),
                     median_N_microbial=float(x.N_microbial.median()))
            for rule in ["detected_atlas_rule", "detected_10reads", "supported", "blast_confirmed"]:
                k = int(x[rule].sum())
                lo, hi = wilson(k, n)
                blo, bhi = cluster_boot(x[rule], x.location_name)
                r[f"{rule}_k"] = k
                r[f"{rule}_prev"] = k / n
                r[f"{rule}_wilson_lo"], r[f"{rule}_wilson_hi"] = lo, hi
                r[f"{rule}_clusterboot_lo"], r[f"{rule}_clusterboot_hi"] = blo, bhi
                r[f"{rule}_cluster_conservative_hi"] = wilson(min(k, nloc) if k else 0, nloc)[1] if k == 0 else np.nan
                r[f"{rule}_icc"] = icc_anova(x[rule], x.location_name)
            k, k10 = r["blast_confirmed_k"], r["detected_10reads_k"]
            if k == 0:
                rr = "detected_10reads" if k10 == 0 else "blast_confirmed"
                hi, chi = r[f"{rr}_wilson_hi"], wilson(0, nloc)[1]
                r["bounded_claim"] = (f"0/{n} {'samples with >=10 filtered pairs' if k10 == 0 else 'BLAST-confirmed detections'}; "
                                      f"prevalence < {hi:.1%} (Wilson 95% upper, independent animals), < {chi:.1%} "
                                      f"if fully clustered by location ({nloc} locations)")
            else:
                r["bounded_claim"] = (f"{k}/{n} BLAST-confirmed screening detections ({k/n:.1%}; Wilson "
                                      f"{r['blast_confirmed_wilson_lo']:.1%}-{r['blast_confirmed_wilson_hi']:.1%}; cluster "
                                      f"bootstrap {r['blast_confirmed_clusterboot_lo']:.1%}-{r['blast_confirmed_clusterboot_hi']:.1%}); "
                                      f"read-level screen, not PCR/histology")
            rows.append(r)
out = pd.DataFrame(rows)
vir = out.target.isin(["BiIV1", "OsHV-1"])
out.loc[vir, "bounded_claim"] = out.loc[vir, "bounded_claim"].str.replace(
    "BLAST-confirmed screening detections", "samples with an UNCONFIRMED read-level screening signal", regex=False).str.replace(
    "read-level screen, not PCR/histology", "needs assembly + geNomad/CheckV (blocked: not installed)", regex=False)
out["label"] = np.where(out.target.isin(["BiIV1", "OsHV-1"]), "UNCONFIRMED VIRAL SCREENING (no read-level claim)",
                        "targeted read-mapping screen")
out.to_csv(f"{F}/parasite_screen.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out[out.stratification == "tissue x disease x prep"][["target", "disease_status", "tissue_name", "dna_prep",
      "n_samples", "detected_atlas_rule_k", "detected_10reads_k", "supported_k", "blast_confirmed_k", "bounded_claim"]].to_string())
