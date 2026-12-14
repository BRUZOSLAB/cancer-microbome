#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 01_build_tables.py
# Purpose: Per-sample table of reads removed as human and of contaminant,
#          human-associated and other bacterial load; the contaminant genus
#          list.
# Inputs:  results/01_trimmed, 03_human_removed, 04_dedup, 05_kraken2,
#          09_tables; $WORK_ROOT/microbiome_qc/batch.tsv.
# Outputs:
#          $COCKLE_ROOT/human_removal_vs_contaminants/tables/{per_sample_human_removal_and_contaminants,
#          bracken_genus_bacteria_v2, contaminant_genus_list}.tsv.
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/03_human_removal_vs_contaminants/scripts/01_build_tables.py
# Note:    Needs scipy and statsmodels (config/envs/stats.requirements.txt).
# ------------------------------------------------------------------------------
"""Build per-sample tables: human-removal read counts and contaminant load.

Inputs (read only):
  results/01_trimmed/<s>.fastp.json          raw and trimmed read counts
  results/03_human_removed/<s>.minimap2.human.log  reads entering human removal
  results/04_dedup/<s>.dedup.json            reads leaving human removal (fastp dedup input)
  results/09_tables/*                        refined Bracken genus table + metadata
  results/05_kraken2/<s>.kraken2.report      genus -> domain map, residual Homo
  ../microbiome_qc/batch.tsv                 flowcell (batch) per run

Run: see the header above.
"""
import json, re, glob, os
import numpy as np
import pandas as pd

ROOT = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
OUT = f"{ROOT}/human_removal_vs_contaminants"
R = f"{ROOT}/results"

# ---------------------------------------------------------------- contaminant list
# Reconciled with atlas/make_atlas.py (SKIN, HUMAN_GUT, HUMAN_OTHER, KITOME, which
# cite Salter et al. 2014 and Eisenhofer et al. 2019) and
# cockle-microbiome/bin/qc_checkpoints.py CONTAMINANT_HINTS. Oral genera added here.
SKIN = ["Cutibacterium", "Propionibacterium", "Staphylococcus", "Corynebacterium", "Micrococcus",
        "Kocuria", "Lawsonella", "Streptococcus", "Dermacoccus"]
ORAL = ["Rothia", "Veillonella", "Haemophilus", "Neisseria", "Fusobacterium", "Porphyromonas",
        "Actinomyces", "Gemella", "Granulicatella", "Prevotella"]
GUT = ["Bacteroides", "Faecalibacterium", "Alistipes", "Phocaeicola", "Parabacteroides",
       "Blautia", "Roseburia", "Ruminococcus", "Bifidobacterium", "Akkermansia", "Enterococcus",
       "Escherichia", "Lactobacillus", "Intestinimonas", "Simiaoa", "Collinsella", "Dorea",
       "Providencia", "Klebsiella"]
HUMAN_OTHER = ["Gardnerella"]
KITOME = """Acinetobacter Afipia Aquabacterium Asticcacaulis Aurantimonas Beijerinckia Bosea
Bradyrhizobium Brevundimonas Caulobacter Craurococcus Devosia Hoeflea Mesorhizobium Methylobacterium
Novosphingobium Ochrobactrum Paracoccus Pedomicrobium Phyllobacterium Rhizobium Agrobacterium Roseomonas
Sphingobium Sphingomonas Sphingopyxis Acidovorax Azoarcus Burkholderia Comamonas Cupriavidus Curvibacter
Delftia Duganella Herbaspirillum Janthinobacterium Kingella Leptothrix Limnobacter Massilia Methylophilus
Methyloversatilis Oxalobacter Pelomonas Polaromonas Ralstonia Schlegelella Sulfuritalea Undibacterium
Variovorax Enhydrobacter Enterobacter Escherichia Nevskia Pseudomonas Pseudoxanthomonas Psychrobacter
Stenotrophomonas Xanthomonas Aeromicrobium Arthrobacter Beutenbergia Brevibacterium Corynebacterium
Curtobacterium Dietzia Geodermatophilus Janibacter Kocuria Microbacterium Micrococcus Microlunatus
Patulibacter Propionibacterium Cutibacterium Rhodococcus Tsukamurella Abiotrophia Bacillus Brevibacillus
Brochothrix Facklamia Paenibacillus Streptococcus Chryseobacterium Dyadobacter Flavobacterium Hydrotalea
Niastella Olivibacter Pedobacter Wautersiella Deinococcus Moraxella Achromobacter""".split()
# Reagent genera with genuine marine members (atlas README); excluded in the "strict" set.
MARINE_AMBIGUOUS = {"Psychrobacter", "Pseudomonas", "Flavobacterium", "Hoeflea", "Paracoccus",
                    "Aurantimonas", "Stenotrophomonas", "Xanthomonas", "Pseudoxanthomonas"}
# Xanthomonas / Pseudoxanthomonas are also run-1 artefact genera (atlas RUN1_ARTEFACT).

human_set = {}
for lst, lab in [(SKIN, "skin"), (ORAL, "oral"), (GUT, "gut"), (HUMAN_OTHER, "other")]:
    for g in lst:
        human_set.setdefault(g, lab)
rows = []
for g in sorted(set(human_set) | set(KITOME)):
    grp = "human_associated" if g in human_set else "reagent"
    rows.append(dict(genus=g, group=grp,
                     human_niche=human_set.get(g, ""),
                     on_reagent_list=g in KITOME,
                     marine_ambiguous=g in MARINE_AMBIGUOUS,
                     source="added here (oral)" if (g in ORAL and g != "Prevotella" and g not in KITOME) else "atlas/make_atlas.py"))
rows.append(dict(genus="Gemykrogvirus", group="reagent_virus", human_niche="", on_reagent_list=True,
                 marine_ambiguous=False, source="correspondence with the data provider (WGA kit contaminant)"))
clist = pd.DataFrame(rows)
clist.to_csv(f"{OUT}/tables/contaminant_genus_list.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- read counts
md = pd.read_csv(f"{R}/09_tables/sample_metadata.tsv", sep="\t")
samples = md["sample_code"].tolist()
rec = []
for s in samples:
    fj = json.load(open(f"{R}/01_trimmed/{s}.fastp.json"))["summary"]
    log = open(f"{R}/03_human_removed/{s}.minimap2.human.log").read()
    in_reads = sum(int(x) for x in re.findall(r"mapped (\d+) sequences", log))
    dj = json.load(open(f"{R}/04_dedup/{s}.dedup.json"))["summary"]
    out_reads = dj["before_filtering"]["total_reads"]
    rec.append(dict(sample_code=s,
                    raw_pairs=fj["before_filtering"]["total_reads"] // 2,
                    trimmed_pairs=fj["after_filtering"]["total_reads"] // 2,
                    human_in_pairs=in_reads // 2,
                    human_out_pairs=out_reads // 2))
rc = pd.DataFrame(rec)
rc["human_removed_pairs"] = rc["human_in_pairs"] - rc["human_out_pairs"]
rc["human_pct_of_input"] = 100 * rc["human_removed_pairs"] / rc["human_in_pairs"]
rc["cockle_nonhost_pct_of_trimmed"] = 100 * rc["human_in_pairs"] / rc["trimmed_pairs"]

# ---------------------------------------------------------------- batch + metadata
bt = pd.read_csv((os.environ.get("WORK_ROOT", "/mnt/slurm-406/ahakimzadeh") + "/microbiome_qc/batch.tsv"), sep="\t", header=None,
                 names=["run_accession", "sample_code_b", "flowcell", "lane"])
keep = ["run_accession", "sample_code", "disease_status", "dna_prep", "source", "tissue_name",
        "location_code", "sampling_year", "sequencing_depth_gb", "instrument", "nonhost_pairs"]
m = md[keep].rename(columns={"nonhost_pairs": "v2_refined_pairs"}).merge(
    bt[["run_accession", "flowcell"]], on="run_accession", how="left")
df = m.merge(rc, on="sample_code")
# % of raw is only meaningful for ENA FASTQ runs; BAM runs start from the
# submitters' cockle-unmapped reads, so their "raw" is already host-depleted.
df["human_pct_of_raw"] = 100 * df["human_removed_pairs"] / df["raw_pairs"]
df.loc[df["source"] == "BAM", "human_pct_of_raw"] = float("nan")

# ---------------------------------------------------------------- genus -> domain, residual Homo
dom, homo = {}, {}
for s in samples:
    cur = None
    for line in open(f"{R}/05_kraken2/{s}.kraken2.report"):
        p = line.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        rank, tid, name = p[3], p[4], p[5].strip()
        if rank == "D":
            cur = name
        elif rank in ("U", "R", "R1"):
            cur = None
        if rank == "G":
            dom.setdefault(tid, cur)
            if name == "Homo":
                homo[s] = int(p[1])
df["kraken_homo_residual_pairs"] = df["sample_code"].map(homo).fillna(0).astype(int)

# ---------------------------------------------------------------- Bracken genus table (v2)
gw = pd.read_csv(f"{R}/09_tables/counts_bracken_genus_wide.tsv", sep="\t", index_col=0)
names = pd.read_csv(f"{R}/09_tables/taxa_bracken_genus.tsv", sep="\t", dtype={"taxon_id": str})
id2name = dict(zip(names["taxon_id"], names["taxon_name"]))
gw.columns = [str(c) for c in gw.columns]
gdom = pd.Series({c: dom.get(c) for c in gw.columns})
missing = gdom[gdom.isna()].index.tolist()
if missing:
    print("genera without domain:", [id2name.get(c) for c in missing])
bac_cols = gdom[gdom == "Bacteria"].index
bac = gw[bac_cols].copy()
bac.columns = [id2name[c] for c in bac_cols]
bac = bac.T.groupby(level=0).sum().T      # safety: merge duplicate names
bac.to_csv(f"{OUT}/tables/bracken_genus_bacteria_v2.tsv", sep="\t")
gemy_id = [c for c in gw.columns if id2name.get(c) == "Gemykrogvirus"]
df["gemykrogvirus_pairs"] = df["sample_code"].map(gw[gemy_id].sum(axis=1) if gemy_id else 0).fillna(0)

HUM = [g for g in clist.query("group=='human_associated'").genus if g in bac.columns]
REA = [g for g in clist.query("group=='reagent'").genus if g in bac.columns]
REA_STRICT = [g for g in REA if g not in MARINE_AMBIGUOUS]
ALL = HUM + REA
tot = bac.sum(axis=1)
load = pd.DataFrame(index=bac.index)
load["bacterial_genus_pairs"] = tot
for lab, gl in [("human_assoc", HUM), ("reagent", REA), ("reagent_strict", REA_STRICT),
                ("combined", ALL), ("combined_strict", HUM + REA_STRICT)]:
    load[f"{lab}_pairs"] = bac[gl].sum(axis=1)
    load[f"{lab}_pct"] = 100 * load[f"{lab}_pairs"] / tot.where(tot > 0)
    # log-ratio of contaminant to all other bacterial genus reads (compositional)
    load[f"{lab}_lr"] = np.log((load[f"{lab}_pairs"] + 0.5) / (tot - load[f"{lab}_pairs"] + 0.5))
df = df.merge(load, left_on="sample_code", right_index=True, how="left")
load_other = tot - bac[ALL].sum(axis=1)
df["other_bacteria_pairs"] = df["sample_code"].map(load_other)      # negative control
# run-1 non-host pairs (04_dedup, after dedup) -> fraction the v2 second host screen called cockle
v1 = pd.DataFrame([{"sample_code": s, "nonhost_pairs": json.load(open(f"{R}/04_dedup/{s}.dedup.json"))["summary"]["after_filtering"]["total_reads"] // 2} for s in samples])
df = df.merge(v1.rename(columns={"nonhost_pairs": "v1_nonhost_pairs"}), on="sample_code", how="left")
df["cockle_leak_frac"] = 1 - df["v2_refined_pairs"] / df["v1_nonhost_pairs"]
df["log10_human_in_pairs"] = np.log10(df["human_in_pairs"])
df["log10_raw_pairs"] = np.log10(df["raw_pairs"])
df.to_csv(f"{OUT}/tables/per_sample_human_removal_and_contaminants.tsv", sep="\t", index=False)

print(f"samples {len(df)}; bacterial genera {bac.shape[1]}; human-assoc present {len(HUM)}; "
      f"reagent present {len(REA)} (strict {len(REA_STRICT)})")
print("human-assoc used:", HUM)
print("reagent used:", REA)
print(df[["human_pct_of_input", "human_pct_of_raw", "bacterial_genus_pairs", "combined_pct"]].describe().T)
