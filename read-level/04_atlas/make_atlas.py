#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_atlas.py
# Purpose: Build the healthy-tissue atlas (v5): Kraken 2 and Kaiju combined at
#          read level, detection rule, evidence tiers and flags, tables,
#          figures and the Excel workbook.
# Inputs:  results/ (04_refined onward, 05_kraken2 reports, 09_tables);
#          verification_v2 tables; verification_v3 units and confirmation
#          tables; manifests/flowcell_map.tsv.
# Outputs: $ATLAS_DIR/tables/*.tsv,
#          figures/{foot,mantle,haemolymph,composition,prevalence_heatmap}_*,
#          atlas_healthy_tissues.xlsx, provenance/.
# Run:     source read-level/config/paths.env && python read-level/04_atlas/make_atlas.py
# Note:    Reads inputs under $COCKLE_ROOT. Writes to --out, default $ATLAS_DIR (paths.env sets it to $COCKLE_ROOT/atlas); give --out <new folder> to rebuild elsewhere.
# Note:    Outputs of an earlier build in that folder are moved to .previous/<timestamp>/.
# ------------------------------------------------------------------------------
"""Healthy-tissue microbial atlas, v5: Kraken2 + Kaiju combined at read level.

v5 (decisions of 2026-10-05). Kaiju works on protein and finds organisms that
Kraken2 misses; the two are complementary and are combined as is standard:

Reads: every read keeps Kraken2's call; a read Kraken2 left unclassified takes
Kaiju's call (Bacteria, Archaea and Viruses only; a species only when it also has
a genus; verification_v3/units/kaiju_extra_counts.tsv). Merged reads of a taxon =
its Kraken2 clade reads + Kaiju's extra reads.

Host noise: Kaiju's extra reads of genera that pure cockle DNA makes Kaiju call
(verification_v3/tables/kaiju_genera_vs_host_noise.tsv, e.g. Streptococcus,
Marinifilum) leave the merged counts and denominators, and Kaiju alone cannot
detect those genera.

Detection (the union): Kraken2's rule on its own counts, OR Kaiju's rule on its
own counts, OR the merged counts pass (>= 10 reads and >= 1% of genus-resolved
reads). Nothing is gated on confirmation, and no Kraken2 detection is lost to the
larger merged denominator. Abundance is on the merged scale (composition <= 100%).

Evidence, shown beside every record and never used to drop it:
  - detected_by: whether Kraken2's own rule, Kaiju's own rule, both, or only the
    merged counts pass
  - evidence_tier: the three-method tier of the Kraken2 unit (verification_v3/
    confirmation) or of the Kaiju-only unit (verification_v3/confirmation_kaiju);
    'merged' when neither method alone detects it
  - blast_contradicts: BLAST places the reads close to another taxon
  - flags (annotation): flowcell_batch, host_noise, animal_dna (BLAST hits mostly
    animal: trematode, cockle), wga_ssdna_virus, reagent_list, human_*, verify_*
  - sum_kaiju_noise_reads_excluded: Kaiju reads dropped as host noise

--kaiju-detections exclude rebuilds v4 exactly (Kraken2 only, triple-confirmed).

------------------------------------------------------------------ v4 docstring
Healthy-tissue microbial atlas, v4: v3 + triple confirmation of every detection.

v4 = atlas/make_atlas.py (v3, md5 4100d85a63de3a148d43b79ddce65b3a) with one change
to what counts as a detection: the v3 rule (>= 10 reads and >= 1% of the sample's
genus-resolved reads) AND the (sample, taxon) unit is triple-confirmed in
verification_v3/confirmation/confirmation_long.tsv (Kraken2 detection + Kaiju
per-read agreement + BLAST nt agreement; verification_v3/METHODS.md). Units that
pass the rule but are only double/single-confirmed are kept for transparency:
  tables/atlas_<rank>.tsv                 + n_detected_rule, n_double, n_single,
                                            n_blast_no_close_hit, n_blast_no_hit per tissue x taxon
  tables/confirmation_<rank>_by_tissue.tsv every rule-detected taxon, tier counts
  tables/detections_<rank>_long.tsv       every rule-detected (sample, taxon), tier, legs
Relative abundances keep the v3 denominator (all genus-resolved reads), so values
of confirmed taxa are unchanged; unconfirmed taxa are simply not detections.
It REFUSES to build if the confirmation table is missing, fails its md5 in
params.json, or lacks a row for any rule-detected unit of the atlas samples.
Writes only inside atlas/.

Run:  ../envs/atlas/bin/python make_atlas.py            (from atlas/)

------------------------------------------------------------------ v3 docstring
Healthy-tissue microbial atlas, v3 (Kraken2 genus and species) for the cockle cohort.

Input is results/ (04_refined onward): the non-host reads re-trimmed (adapters, poly-G, 50 bp floor,
low complexity), screened again against three C. edule assemblies, and classified
with Kraken2 at confidence 0.05 (results/provenance/CHOSEN_CONFIDENCE).
Counts are Kraken2 clade counts read from the reports, not Bracken estimates:
Bracken's redistribution created most of the run-1 artefact species.

v3 applies the read-level, host-noise and batch checks of verification_v2/
(REPORT.md there):
  - Arcobacteraceae genera are merged into one entry (NCBI still splits genera
    that k-mers cannot separate: Arcobacter, Poseidonibacter, Aliarcobacter, ...)
  - "Renibacterium" is relabelled: the reads are a relative ~96.7% identical to
    R. salmoninarum that lacks msa (p57); it is not the BKD agent
  - flowcell_batch also covers genera whose detection depends on flowcell within
    the same site and year (verification_v2/batch/batch_within_site_year.tsv)
  - host_noise: genera that pure cockle reads produce at a comparable rate
  - verify_origin: genuine DNA whose source (environment vs processing) is open
  - WGA haemolymph: prevalence only; its abundances are dominated by one amplified
    mobile element and are not shown

Reads only results/, verification_v2 and manifests/flowcell_map.tsv; writes only inside atlas/.

Run:  ../envs/atlas/bin/python make_atlas.py            (from atlas/)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches
import matplotlib.ticker
from matplotlib.colors import LinearSegmentedColormap

ATLAS = Path(os.environ.get("ATLAS_DIR", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data/atlas"))   # atlas/ (output here)
ARCHIVE = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
CONFIRM_DIR = ARCHIVE / "verification_v3" / "confirmation"
CONFIRM = CONFIRM_DIR / "confirmation_long.tsv"
V3 = ARCHIVE / "verification_v3"
KAIJU_UNITS = V3 / "units" / "kaiju_units.tsv"
KAIJU_ONLY_UNITS = V3 / "units" / "kaiju_only_units.tsv"
KAIJU_EXTRA = V3 / "units" / "kaiju_extra_counts.tsv"
CONFIRM_K_DIR = V3 / "confirmation_kaiju"
CONFIRM_K = CONFIRM_K_DIR / "confirmation_long.tsv"
RESULTS = ARCHIVE / "results"
TABLES_IN = RESULTS / "09_tables"
KRAKEN_IN = RESULTS / "05_kraken2"
FLOWCELLS = ARCHIVE / "manifests" / "flowcell_map.tsv"
VERIFY = ARCHIVE / "verification_v2"
BATCH_SITE_YEAR = VERIFY / "batch" / "batch_within_site_year.tsv"
HOST_NOISE_TABLE = VERIFY / "tables" / "atlas_genera_vs_host_noise.tsv"
# v5: what the BLAST hits of each genus are (verification_v3/scripts/07_blast_hit_groups.py)
BLAST_GROUPS = ARCHIVE / "verification_v3" / "tables" / "blast_hit_groups_by_genus.tsv"
# v5: genera Kaiju produces from pure cockle reads (verification_v3/scripts/09_kaiju_host_noise.py)
KAIJU_HOST_NOISE = ARCHIVE / "verification_v3" / "tables" / "kaiju_genera_vs_host_noise.tsv"
ARCO_FAMILY = "2808963"   # Arcobacteraceae: genus rows inside it are merged into this one
MERGED_NAME = {2808963: "Arcobacteraceae"}
RELABEL = {  # taxon_id -> name used in the atlas (verification_v2 read-level check)
    1645: "Renibacterium-related (not R. salmoninarum)",
    1646: "Renibacterium sp. (related to R. salmoninarum)",
}
ABUNDANCE_NOT_SHOWN = {"haemolymph"}   # WGA: presence/absence only
HOST_ARTEFACT = {"9606", "9605"}   # Homo sapiens / Homo: host reads falling back to human

TISSUES = {  # metadata tissue_name -> label used everywhere in the atlas
    "foot": "foot",
    "mantle": "mantle",
    "haemolymph": "haemolymph",
    "none": "unassigned",
}

# Flags (annotation only; nothing is removed). See README for sources.
KITOME = set("""Acinetobacter Afipia Aquabacterium Asticcacaulis Aurantimonas Beijerinckia Bosea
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
Niastella Olivibacter Pedobacter Wautersiella Deinococcus Moraxella Achromobacter""".split())
SKIN = {"Cutibacterium", "Propionibacterium", "Staphylococcus", "Corynebacterium", "Micrococcus",
        "Kocuria", "Lawsonella", "Streptococcus"}
RUN1_ARTEFACT = {"Xanthomonas", "Mycobacterium", "Buchnera", "Obesumbacterium", "Dyella", "Bordetella",
                 "Bernardetia", "Chlorogloeopsis", "Pseudoxanthomonas", "Wenyingzhuangia"}
HUMAN_GUT = {"Bacteroides", "Faecalibacterium", "Alistipes", "Phocaeicola", "Parabacteroides", "Prevotella",
             "Blautia", "Roseburia", "Ruminococcus", "Bifidobacterium", "Akkermansia", "Enterococcus",
             "Escherichia", "Lactobacillus", "Intestinimonas", "Simiaoa", "Collinsella", "Dorea",
             "Providencia", "Klebsiella"}   # P. heimbachae (faecal); Klebsiella unresolved enteric
PATHOGEN_NAMES = {"Salmonella", "Piscirickettsia"}   # name only after read-level checks
# Species-level review (2026-09-27): genera whose resolved species are
# human-associated, reagent-associated or named after human clinical isolates.
HUMAN_OTHER = {"Gardnerella"}            # G. swidsinskii: human vaginal
VERIFY_NAME = {"Haematobacter"}          # H. massiliensis: type strains from human blood
VERIFY_ORIGIN = {"Leclercia", "Renibacterium"}  # real DNA (read-level check); source not resolved
# host_noise added from the pure-cockle control (analysis_20261016/B_negative_controls): Kaiju calls
# Campylobacter on cockle assembly fragments and simulated reads at 117-186 per million, a rate the
# escaped-read table (HOST_NOISE_TABLE) misses. Annotation only; counts are unchanged (2026-10-17).
HOST_NOISE_EXTRA = {"Campylobacter"}
# Three runs that add one Brevundimonas strain and one Agrobacterium pusense strain, identical in all 26 libraries
# on them (analysis_20261016/I_batch_strain). HMT73CCXX (1 library, ENCE16_BNg14) was dropped on 2026-11-04: its
# Brevundimonas is another species. Dropping it changes no flag at genus or species rank and no foot sample.
BATCH_FLOWCELLS = {"HNN5MDSXY", "HNTVHDSXY", "HTH7TDSXY"}

# Palette: light mode, static figures.
SURFACE = "#fcfcfb"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7"]
OTHER = "#c3c2b7"
SEQ = ["#fcfcfb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--min-reads", type=int, default=10,
                   help="reads a taxon needs in a sample to count as detected (default 10)")
    p.add_argument("--genus-min-ra", type=float, default=0.01,
                   help="genus: minimum fraction of the sample's microbial reads (default 0.01 = 1%%)")
    p.add_argument("--species-min-ra", type=float, default=0.01,
                   help="species: minimum fraction of the sample's microbial reads (default 0.01 = 1%%)")
    p.add_argument("--min-samples", type=int, default=2,
                   help="detections a taxon needs to be core/common and to be drawn (default 2)")
    p.add_argument("--core", type=float, default=0.5, help="prevalence for 'core' (default 0.5)")
    p.add_argument("--common", type=float, default=0.1, help="prevalence for 'common' (default 0.1)")
    p.add_argument("--heatmap-per-tissue", type=int, default=10,
                   help="top taxa taken from each tissue for the heatmap (default 10)")
    p.add_argument("--card-top", type=int, default=25, help="taxa per tissue card (default 25)")
    p.add_argument("--confirmed-tiers", default="triple",
                   help="comma list of confirmation tiers a KRAKEN2 detection needs (default: triple)")
    p.add_argument("--kaiju-detections", choices=("include", "exclude"), default="include",
                   help="include Kaiju's own detections (default; v5) or leave them out (= v4)")
    p.add_argument("--out", default=str(ATLAS),
                   help="output folder (default: atlas/; a test build can go elsewhere)")
    p.add_argument("--kaiju-pending", action="store_true",
                   help="build before confirmation_kaiju exists; Kaiju-only records get tier 'pending'")
    return p.parse_args()


_TX = None


def taxonomy():
    """The NCBI taxdump the confirmation used (verification_v3/taxonomy/CURRENT); loaded once."""
    global _TX
    if _TX is not None:
        return _TX
    sys.path.insert(0, str(V3 / "scripts"))
    import v3common
    _TX = v3common.Taxonomy(V3 / "taxonomy" / (V3 / "taxonomy" / "CURRENT").read_text().strip())
    return _TX


def kaiju_noise_genera() -> set:
    """Genus taxids (current NCBI) whose Kaiju calls pure cockle DNA produces at a
    rate the samples do not clearly exceed (verification_v3/09_kaiju_host_noise.py:
    compatible_with_host_noise). Kaiju's extra reads of these genera are host noise:
    they leave the merged counts, and Kaiju alone cannot detect them (2026-10-05)."""
    if not KAIJU_HOST_NOISE.is_file():
        sys.exit(f"REFUSING: {KAIJU_HOST_NOISE} missing (verification_v3 09_kaiju_host_noise.py)")
    kn = pd.read_csv(KAIJU_HOST_NOISE, sep="\t", dtype={"taxid": str})
    return set(kn[kn.kaiju_host_noise_call == "compatible_with_host_noise"].taxid)


def kraken_id_map(counts: pd.DataFrame) -> dict:
    """current NCBI taxid -> the Kraken2 DB taxid(s) of the same taxon. Kaiju and the
    taxdump use current ids; Kraken2's DB (2025) can carry an older id."""
    TX = taxonomy()
    m = {}
    for t in counts.taxon_id.unique():
        cur = ARCO_FAMILY if str(t) == ARCO_FAMILY else TX.resolve(str(t))
        if cur:
            m.setdefault(cur, set()).add(int(t))
    return m


def to_kraken_id(cur: str, m: dict) -> int:
    ids = m.get(cur)
    return int(cur) if not ids or int(cur) in ids else min(ids)


def load_kaiju_extra(md: pd.DataFrame, counts: pd.DataFrame, args) -> pd.DataFrame:
    """Reads Kaiju classified and Kraken2 did not (verification_v3/01c_kaiju_extra.py),
    as genus and species clade counts per sample, keyed like the Kraken2 rows.
    Bacteria, Archaea and Viruses only; Arcobacteraceae genera -> the family entry."""
    cols = ["sample_code", "rank", "taxon_id", "kaiju_extra_reads", "kaiju_noise_reads", "extra_name"]
    if args.kaiju_detections == "exclude":
        return pd.DataFrame(columns=cols).astype({"taxon_id": int, "kaiju_extra_reads": int, "kaiju_noise_reads": int})
    noisy = kaiju_noise_genera()
    prm = json.loads((V3 / "units" / "kaiju_extra.params.json").read_text())
    if prm["outputs_md5"]["kaiju_extra_counts.tsv"] != hashlib.md5(KAIJU_EXTRA.read_bytes()).hexdigest():
        sys.exit(f"REFUSING: {KAIJU_EXTRA} md5 differs from kaiju_extra.params.json")
    e = pd.read_csv(KAIJU_EXTRA, sep="\t", dtype={"taxid": str})
    e = e[e["sample"].isin(md.sample_code)]
    TX = taxonomy()
    microbial = {"2", "2157", "10239"}
    keys = {}
    for t in e.taxid.unique():
        lin = TX.lineage(t)
        if not lin or microbial.isdisjoint(lin):
            keys[t] = (None, None)
            continue
        g = ARCO_FAMILY if ARCO_FAMILY in lin else TX.at_rank(t, "genus")
        keys[t] = (g, TX.at_rank(t, "species"))
    rows = []
    for s_, t, n in zip(e["sample"], e.taxid, e.reads):
        g, sp = keys[t]
        if g:
            keep, noise = (0, n) if g in noisy else (n, 0)
            rows.append((s_, "genus", g, keep, noise))
            if sp:   # species only with a genus: same reads as the genus denominator
                rows.append((s_, "species", sp, keep, noise))
    x = pd.DataFrame(rows, columns=["sample_code", "rank", "cur", "kaiju_extra_reads", "kaiju_noise_reads"])
    x = x.groupby(["sample_code", "rank", "cur"], as_index=False)[["kaiju_extra_reads", "kaiju_noise_reads"]].sum()
    m = kraken_id_map(counts)
    x["taxon_id"] = [to_kraken_id(c, m) for c in x.cur]
    x["extra_name"] = ["Arcobacteraceae" if c == ARCO_FAMILY else TX.name.get(c, c) for c in x.cur]
    return x.groupby(["sample_code", "rank", "taxon_id"], as_index=False).agg(
        kaiju_extra_reads=("kaiju_extra_reads", "sum"), kaiju_noise_reads=("kaiju_noise_reads", "sum"),
        extra_name=("extra_name", "first"))[cols]


def load_kaiju(md: pd.DataFrame, counts: pd.DataFrame, args) -> pd.DataFrame:
    """Kaiju's own detections in the atlas samples, keyed by the Kraken2 taxid of the
    same taxon (so they join the Kraken2 rows), with the Kaiju-only confirmation."""
    cols = ["sample_code", "rank", "taxon_id", "kaiju_name", "kaiju_reads", "kaiju_rel_abundance",
            "kaiju_also_kraken_unit", "kaiju_tier", "kaiju_legs", "kaiju_kraken_status", "kaiju_blast_status",
            "kaiju_blast_agree", "kaiju_blast_disagree_close", "kaiju_blast_with_hit"]
    if args.kaiju_detections == "exclude":
        return pd.DataFrame(columns=cols).astype({"taxon_id": int, "kaiju_reads": float, "kaiju_rel_abundance": float})
    ku = pd.read_csv(KAIJU_UNITS, sep="\t", dtype={"taxid": str})
    ku = ku[ku["sample"].isin(md.sample_code)].copy()
    # Kaiju taxids are current NCBI ids; Kraken2's DB (2025) can carry an older id
    # for the same taxon. Map each current id to the Kraken2 id that resolves to it.
    m = kraken_id_map(counts)
    ku["taxon_id"] = [to_kraken_id(t, m) for t in ku.taxid]
    # a Kaiju unit whose genus is Kaiju host noise is not a Kaiju detection
    TX, noisy = taxonomy(), kaiju_noise_genera()
    def genus_of(t):
        lin = TX.lineage(t)
        return ARCO_FAMILY if ARCO_FAMILY in lin or t == ARCO_FAMILY else TX.at_rank(t, "genus")
    ku = ku[[genus_of(t) not in noisy for t in ku.taxid]]
    ku = ku.rename(columns={"sample": "sample_code", "name": "kaiju_name", "reads": "kaiju_reads",
                            "rel_abundance": "kaiju_rel_abundance", "kraken_unit": "kaiju_also_kraken_unit"})
    only = ku.kaiju_also_kraken_unit == "no"
    if CONFIRM_K.is_file():
        prm = json.loads((CONFIRM_K_DIR / "params.json").read_text())
        if prm["outputs_md5"]["confirmation_long.tsv"] != hashlib.md5(CONFIRM_K.read_bytes()).hexdigest():
            sys.exit(f"REFUSING: {CONFIRM_K} md5 differs from its params.json")
        if prm["unit_list_md5"] != hashlib.md5(KAIJU_ONLY_UNITS.read_bytes()).hexdigest():
            sys.exit(f"REFUSING: {CONFIRM_K} was built from a different kaiju_only_units.tsv")
        ck = pd.read_csv(CONFIRM_K, sep="\t", dtype={"taxid": str})
        ck = ck.rename(columns={"sample": "sample_code", "tier": "kaiju_tier", "legs": "kaiju_legs",
                                "kraken_status": "kaiju_kraken_status", "blast_status": "kaiju_blast_status",
                                "blast_agree": "kaiju_blast_agree", "blast_disagree_close": "kaiju_blast_disagree_close",
                                "blast_with_hit": "kaiju_blast_with_hit"})
        ku = ku.merge(ck[["sample_code", "rank", "taxid", "kaiju_tier", "kaiju_legs", "kaiju_kraken_status",
                          "kaiju_blast_status", "kaiju_blast_agree", "kaiju_blast_disagree_close",
                          "kaiju_blast_with_hit"]], on=["sample_code", "rank", "taxid"], how="left")
        lacking = ku[(ku.kaiju_also_kraken_unit == "no") & ku.kaiju_tier.isna()]
        if len(lacking):
            sys.exit(f"REFUSING: {len(lacking)} Kaiju-only detections have no confirmation row, e.g. "
                     f"{lacking[['sample_code', 'rank', 'taxid']].head().values.tolist()}")
    elif args.kaiju_pending:
        for c in ("kaiju_tier", "kaiju_legs", "kaiju_kraken_status", "kaiju_blast_status"):
            ku[c] = np.where(only, "pending", None)
        for c in ("kaiju_blast_agree", "kaiju_blast_disagree_close", "kaiju_blast_with_hit"):
            ku[c] = 0
    else:
        sys.exit(f"REFUSING: {CONFIRM_K} missing (run verification_v3 06k_combine_kaiju.py, "
                 "or pass --kaiju-pending)")
    return ku[cols]


def load_confirmation(md: pd.DataFrame) -> pd.DataFrame:
    """confirmation_long.tsv for the atlas samples, md5-checked against params.json."""
    if not CONFIRM.is_file() or not (CONFIRM_DIR / "params.json").is_file():
        sys.exit(f"REFUSING: {CONFIRM} (or params.json) missing: run verification_v3 first")
    prm = json.loads((CONFIRM_DIR / "params.json").read_text())
    want = prm["outputs_md5"]["confirmation_long.tsv"]
    got = hashlib.md5(CONFIRM.read_bytes()).hexdigest()
    if want != got:
        sys.exit(f"REFUSING: {CONFIRM} md5 {got} != params.json {want}")
    c = pd.read_csv(CONFIRM, sep="\t", dtype={"taxid": int})
    c = c[c["sample"].isin(md.sample_code)].rename(columns={"sample": "sample_code", "taxid": "taxon_id"})
    return c[["sample_code", "rank", "taxon_id", "tier", "legs", "kaiju_status", "blast_status", "genus_unit_tier",
              "blast_agree", "blast_disagree_close", "blast_with_hit"]]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson(k: np.ndarray, n: np.ndarray, z: float = 1.96) -> tuple[np.ndarray, np.ndarray]:
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)


def current_names() -> dict:
    """taxon_id -> display name under the current NCBI taxonomy (the one the
    confirmation used). The Kraken2 DB (2025) carries older names: renamed taxa
    keep their taxid, so this is a relabel only. A genus whose Kraken2 clade
    also holds species NCBI has since moved to another genus is shown as
    'Genus (incl. NewGenus)', matching the combine's also_accepted genera."""
    c = pd.read_csv(CONFIRM, sep="\t", dtype=str, keep_default_na=False,
                    usecols=["rank", "taxid", "kraken_name", "ncbi_name", "also_accepted"])
    out = {}
    for (tid, kn, nn), g in c.groupby(["taxid", "kraken_name", "ncbi_name"]):
        also = sorted({a for v in g.also_accepted for a in v.split(";") if a})
        name = nn or kn
        if also:
            name += f" (incl. {', '.join(also)})"
        if name != kn:
            out[int(tid)] = name
    return out


def load(args) -> tuple[pd.DataFrame, pd.DataFrame]:
    md = pd.read_csv(TABLES_IN / "sample_metadata.tsv", sep="\t")
    md = md[(md.disease_status == "healthy") & (md.analysed.astype(str).str.lower() == "true")]
    md = md[md.tissue_name.isin(TISSUES)].copy()
    md["tissue"] = md.tissue_name.map(TISSUES)
    fc = pd.read_csv(FLOWCELLS, sep="\t")
    dom = fc.sort_values("reads").groupby("sample_code").tail(1).set_index("sample_code").flowcell
    md["flowcell"] = md.sample_code.map(dom)
    rows = []
    for s in md.sample_code:
        inside, d0 = False, 0
        with (KRAKEN_IN / f"{s}.kraken2.report").open() as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                depth = len(f[5]) - len(f[5].lstrip(" "))
                if inside and depth <= d0:
                    inside = False
                if f[4] == ARCO_FAMILY:   # the family clade count stands in for its genera
                    inside, d0 = True, depth
                    if int(f[1]) > 0:
                        rows.append((s, "genus", int(f[4]), MERGED_NAME[int(f[4])], int(f[1])))
                    continue
                if inside and f[3] == "G":
                    continue
                if f[3] in ("G", "S") and f[4] not in HOST_ARTEFACT and int(f[1]) > 0:
                    rows.append((s, "genus" if f[3] == "G" else "species", int(f[4]), f[5].strip(), int(f[1])))
    counts = pd.DataFrame(rows, columns=["sample_code", "rank", "taxon_id", "taxon_name", "reads"])
    return md, counts


def flags_for(atlas: pd.DataFrame, det: pd.DataFrame, md: pd.DataFrame, v5: bool = True) -> pd.Series:
    genus = atlas.taxon_name.str.split().str[0]
    hot = set(md[md.flowcell.isin(BATCH_FLOWCELLS)].sample_code)
    n_hot, n_other = len(hot), len(md) - len(hot)
    in_hot = det[det.sample_code.isin(hot)].groupby("taxon_id").sample_code.nunique() / max(n_hot, 1)
    in_other = det[~det.sample_code.isin(hot)].groupby("taxon_id").sample_code.nunique() / max(n_other, 1)
    batch = {t for t in atlas.taxon_id.unique()
             if in_hot.get(t, 0) >= 0.5 and in_other.get(t, 0) < 0.1}
    bsy = pd.read_csv(BATCH_SITE_YEAR, sep="\t")
    batch_genera = set(bsy[bsy.q < 0.05].genus)
    hn = pd.read_csv(HOST_NOISE_TABLE, sep="\t")
    host_noise = set(hn[hn.host_noise_call == "compatible_with_host_noise"].genus) | HOST_NOISE_EXTRA
    # animal_dna: in either confirmation round, >= 20 BLASTed reads with a hit and
    # >= 50% of them animal (trematode, mollusc, other Metazoa). Annotation only.
    animal = set()
    # wga_ssdna_virus: circular ssDNA viruses (Cressdnaviricota, Microviridae), which
    # phi29 whole-genome amplification copies far more than anything else.
    ssdna = set()
    if v5:
        TX = taxonomy()
        lineage_of = {t: TX.lineage(ARCO_FAMILY if str(t) == ARCO_FAMILY else (TX.resolve(str(t)) or str(t)))
                      for t in atlas.taxon_id.unique()}
        ssdna = {t for t, lin in lineage_of.items() if {"2732416", "10841"} & set(lin)}
    if v5 and BLAST_GROUPS.is_file():
        bg = pd.read_csv(BLAST_GROUPS, sep="\t")
        animal = set(bg[(bg.reads_with_hit >= 20) & (bg.share_animal >= 0.5)].genus)
    out = []
    for tid, g in zip(atlas.taxon_id, genus):
        f = []
        if g in RUN1_ARTEFACT: f.append("run1_artefact")
        if tid in batch or g in batch_genera: f.append("flowcell_batch")
        if g in host_noise: f.append("host_noise")
        if g in animal: f.append("animal_dna")
        if tid in ssdna: f.append("wga_ssdna_virus")
        if g in SKIN: f.append("human_skin")
        if g in HUMAN_GUT: f.append("human_gut")
        if g in HUMAN_OTHER: f.append("human_other")
        if g in VERIFY_NAME: f.append("verify_name")
        if g in KITOME: f.append("reagent_list")
        if g in PATHOGEN_NAMES: f.append("verify_pathogen_name")
        if g in VERIFY_ORIGIN: f.append("verify_origin")
        out.append(";".join(f))
    return pd.Series(out, index=atlas.index)


def per_rank(counts: pd.DataFrame, md: pd.DataFrame, rank: str, min_ra: float, args, conf: pd.DataFrame,
             kaiju: pd.DataFrame, extra: pd.DataFrame):
    d = counts[counts["rank"] == rank][["sample_code", "taxon_id", "taxon_name", "reads"]].copy()
    # ONE denominator for both ranks: all reads resolved to genus. Dividing species
    # by species-resolved reads (a smaller number) let a species pass 1% where its
    # own genus did not. With a shared denominator a species can never exceed its
    # genus, so a detected species always implies a detected genus.
    # (v4: with confirmation per rank, a confirmed species no longer implies a
    # confirmed genus; detections_<rank>_long.tsv carries genus_unit_tier.)
    total = counts[counts["rank"] == "genus"].groupby("sample_code").reads.sum()
    d["rel_abundance"] = d.reads / d.sample_code.map(total)
    d["detected_rule"] = (d.reads >= args.min_reads) & (d.rel_abundance >= min_ra)
    # v4: a rule detection counts only if its unit is confirmed at an allowed tier
    cr = conf[conf["rank"] == rank].drop(columns="rank")
    d = d.merge(cr, on=["sample_code", "taxon_id"], how="left")
    lacking = d[d.detected_rule & d.tier.isna()]
    if len(lacking):
        sys.exit(f"REFUSING: {len(lacking)} {rank} detections have no confirmation row, e.g. "
                 f"{lacking[['sample_code', 'taxon_id']].head().values.tolist()}")
    tiers = set(args.confirmed_tiers.split(","))
    d["detected_kraken"] = d.detected_rule & d.tier.isin(tiers)
    # v5: read-level merge. Every read keeps Kraken2's call; reads Kraken2 left
    # unclassified take Kaiju's call (kaiju_extra_counts.tsv). Merged reads =
    # Kraken2 clade reads + Kaiju's extra reads, over one merged denominator.
    ex = extra[extra["rank"] == rank].drop(columns="rank")
    kr = kaiju[kaiju["rank"] == rank].drop(columns="rank")
    d = d.merge(ex, on=["sample_code", "taxon_id"], how="outer").merge(kr, on=["sample_code", "taxon_id"], how="outer")
    d["kaiju_rule"] = d.kaiju_reads.notna()
    d["detected_rule"] = d.detected_rule.fillna(False).astype(bool)
    d["detected_kraken"] = d.detected_kraken.fillna(False).astype(bool)
    d["kraken_reads"] = d.reads.fillna(0).astype(int)
    d["kaiju_extra_reads"] = d.kaiju_extra_reads.fillna(0).astype(int)
    d["kaiju_noise_reads"] = d.kaiju_noise_reads.fillna(0).astype(int)
    d["kraken_rel_abundance"] = d.rel_abundance.fillna(0.0)
    d["taxon_name"] = d.taxon_name.fillna(d.extra_name).fillna(d.kaiju_name)
    both = d.kaiju_rule & (d.kaiju_also_kraken_unit == "yes")
    if not (both == (d.kaiju_rule & d.detected_rule)).all():
        sys.exit(f"REFUSING: {rank}: kaiju_units.tsv disagrees with the Kraken2 rule about which "
                 "Kaiju detections are also Kraken2 detections")
    extra_total = extra[extra["rank"] == "genus"].groupby("sample_code").kaiju_extra_reads.sum()
    merged_total = total.add(extra_total, fill_value=0)
    d["reads"] = d.kraken_reads + d.kaiju_extra_reads
    d["rel_abundance"] = d.reads / d.sample_code.map(merged_total)
    d["merged_rule"] = (d.reads >= args.min_reads) & (d.rel_abundance >= min_ra)
    # v5 detection (decisions of 2026-10-05): the union. A taxon is detected when
    # Kraken2's rule (its own counts), Kaiju's rule (its own counts; not for Kaiju
    # host-noise genera) or the merged counts pass. Nothing is gated on
    # confirmation, and no Kraken2 detection is lost to the larger merged
    # denominator. v4 (--kaiju-detections exclude) keeps the triple gate.
    # detected_by: which method's own rule passes (kraken, kaiju, both), or 'merged'.
    d["detected"] = ((d.detected_rule | d.kaiju_rule | d.merged_rule) if args.kaiju_detections == "include"
                     else d.detected_kraken)
    d["detected_by"] = np.select([d.detected_rule & d.kaiju_rule, d.detected_rule, d.kaiju_rule, d.merged_rule],
                                 ["kraken+kaiju", "kraken", "kaiju", "merged"], "")
    # Evidence, annotation only: the Kraken2 unit's tier, else the Kaiju-only unit's
    # tier, else 'merged' (no single-method unit was tested). blast_contradicts:
    # the record's BLASTed reads mostly sit close (genus >= 90%, species >= 97% over
    # >= 80% of the read) to ANOTHER taxon: >= 3 such reads, more than agreeing
    # reads, and >= half of the reads with any hit. No hit is never a contradiction.
    def blast_contradicts(agree, close, hit):
        agree, close, hit = (pd.to_numeric(x, errors="coerce").fillna(0) for x in (agree, close, hit))
        return (close >= 3) & (close > agree) & (close >= 0.5 * hit)
    d["evidence_tier"] = np.select([d.detected_rule, d.kaiju_rule], [d.tier, d.kaiju_tier], "merged")
    # Hybrid view: Kraken2 + Kaiju detect, BLAST approves. Approved = BLAST confirmed
    # the record on its own reads (Kraken2 unit: its clade reads; Kaiju-only unit:
    # Kaiju's reads). Merged-only records were never BLASTed: not approved.
    d["blast_approved"] = np.where(d.detected_rule, d.blast_status == "confirmed",
                                   d.kaiju_blast_status == "confirmed")
    d["blast_contradicts"] = np.where(d.detected_rule,
                                      blast_contradicts(d.blast_agree, d.blast_disagree_close, d.blast_with_hit),
                                      blast_contradicts(d.kaiju_blast_agree, d.kaiju_blast_disagree_close,
                                                        d.kaiju_blast_with_hit))
    rule = d[d.detected_rule].merge(md[["sample_code", "tissue"]], on="sample_code")
    det = d[d.detected].merge(md[["sample_code", "tissue"]], on="sample_code")

    n_by_tissue = md.groupby("tissue").size()
    names = d.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    ko = det.detected_by.isin(["kaiju", "merged"])
    k1 = det.detected_by == "kaiju"
    det = det.assign(kaiju_added=ko, by_kaiju=det.kaiju_rule, kraken_triple=det.detected_kraken,
                     merged_only=det.detected_by == "merged", contradicted=det.blast_contradicts.astype(bool),
                     approved=det.blast_approved.astype(bool),
                     ko_triple=k1 & (det.kaiju_tier == "triple"), ko_double=k1 & (det.kaiju_tier == "double"),
                     ko_single=k1 & (det.kaiju_tier == "single"), ko_pending=k1 & (det.kaiju_tier == "pending"))
    g = det.groupby(["tissue", "taxon_id"])
    atlas = pd.DataFrame({
        "n_detected": g.size(),
        "sum_rel_abundance": g.rel_abundance.sum(),
        "median_rel_abundance_when_detected": g.rel_abundance.median(),
        "max_rel_abundance": g.rel_abundance.max(),
        "median_reads_when_detected": g.reads.median(),
        "n_detected_kraken_triple": g.kraken_triple.sum(),
        "n_detected_by_kaiju": g.by_kaiju.sum(),
        "n_without_kraken_rule": g.kaiju_added.sum(),
        "n_kaiju_only_triple": g.ko_triple.sum(),
        "n_kaiju_only_double": g.ko_double.sum(),
        "n_kaiju_only_single": g.ko_single.sum(),
        "n_kaiju_only_pending": g.ko_pending.sum(),
        "n_merged_only": g.merged_only.sum(),
        "n_blast_contradicts": g.contradicted.sum(),
        "n_blast_approved": g.approved.sum(),
        "sum_kraken_reads": g.kraken_reads.sum(),
        "sum_kaiju_extra_reads": g.kaiju_extra_reads.sum(),
        "sum_kaiju_noise_reads_excluded": g.kaiju_noise_reads.sum(),
    }).reset_index()
    atlas["share_reads_kaiju"] = atlas.sum_kaiju_extra_reads / (atlas.sum_kraken_reads + atlas.sum_kaiju_extra_reads)
    atlas["n_samples"] = atlas.tissue.map(n_by_tissue)
    atlas["prevalence"] = atlas.n_detected / atlas.n_samples
    lo, hi = wilson(atlas.n_detected.to_numpy(float), atlas.n_samples.to_numpy(float))
    atlas["prevalence_ci95_low"], atlas["prevalence_ci95_high"] = lo, hi
    atlas["mean_rel_abundance"] = atlas.sum_rel_abundance / atlas.n_samples
    atlas["prevalence_blast_approved"] = atlas.n_blast_approved / atlas.n_samples
    # A single detection is an anecdote: at n = 6, one sample is already 17%.
    enough = atlas.n_detected >= args.min_samples
    atlas["class"] = np.select([enough & (atlas.prevalence >= args.core), enough & (atlas.prevalence >= args.common)],
                               ["core", "common"], "rare")
    atlas["taxon_name"] = atlas.taxon_id.map(names)
    atlas["rank"] = rank
    atlas["flags"] = flags_for(atlas, det, md, v5=args.kaiju_detections == "include")
    kraken_names = counts[counts["rank"] == rank].drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    atlas["kraken_db_name"] = atlas.taxon_id.map(kraken_names).fillna("")   # "" = not in the Kraken2 DB
    names = names.copy()
    names.update(pd.Series(current_names()))
    names.update(pd.Series(RELABEL))
    atlas["taxon_name"] = atlas.taxon_id.map(names)
    wga = atlas.tissue.isin(ABUNDANCE_NOT_SHOWN)
    atlas["abundance_interpretable"] = ~wga
    # v4 transparency: every rule detection of the taxon in the tissue, by tier
    g2 = rule.groupby(["tissue", "taxon_id"])
    tr = pd.DataFrame({
        "n_detected_rule": g2.size(),
        "n_triple": g2.tier.apply(lambda x: int((x == "triple").sum())),
        "n_double": g2.tier.apply(lambda x: int((x == "double").sum())),
        "n_double_kraken_kaiju": g2.legs.apply(lambda x: int((x == "kraken+kaiju").sum())),
        "n_double_kraken_blast": g2.legs.apply(lambda x: int((x == "kraken+blast").sum())),
        "n_single": g2.tier.apply(lambda x: int((x == "single").sum())),
        "n_blast_no_close_hit": g2.blast_status.apply(lambda x: int((x == "no_close_hit").sum())),
        "n_blast_no_hit": g2.blast_status.apply(lambda x: int((x == "no_hit").sum())),
    }).reset_index()
    atlas = atlas.merge(tr, on=["tissue", "taxon_id"], how="left")
    tr_cols = [c for c in tr.columns if c.startswith("n_")]
    atlas[tr_cols] = atlas[tr_cols].fillna(0).astype(int)      # Kaiju-only taxa: no Kraken2 rule detection
    tr["taxon_name"] = tr.taxon_id.map(names)
    tr["rank"] = rank
    tr["n_samples"] = tr.tissue.map(n_by_tissue)
    tr["share_confirmed"] = tr.n_triple / tr.n_detected_rule
    tr = tr[["tissue", "n_samples", "rank", "taxon_id", "taxon_name", "n_detected_rule", "n_triple", "share_confirmed",
             "n_double", "n_double_kraken_kaiju", "n_double_kraken_blast", "n_single", "n_blast_no_close_hit",
             "n_blast_no_hit"]]
    tr = tr.sort_values(["tissue", "n_detected_rule"], ascending=[True, False])
    # every candidate record: a Kraken2 rule detection, a Kaiju detection, or both
    cand = d[d.detected_rule | d.kaiju_rule | d.merged_rule].merge(md[["sample_code", "tissue"]], on="sample_code")
    long = cand[["sample_code", "tissue", "taxon_id", "detected_by", "detected", "rel_abundance", "reads",
                 "kraken_reads", "kaiju_extra_reads", "kaiju_noise_reads", "kraken_rel_abundance", "kaiju_reads", "kaiju_rel_abundance",
                 "evidence_tier", "blast_approved", "blast_contradicts", "tier", "legs", "kaiju_status", "blast_status", "genus_unit_tier",
                 "kaiju_tier", "kaiju_legs", "kaiju_kraken_status", "kaiju_blast_status"]].copy()
    long = long.rename(columns={"reads": "merged_reads", "rel_abundance": "merged_rel_abundance",
                                "kaiju_reads": "kaiju_own_reads", "kaiju_rel_abundance": "kaiju_own_rel_abundance",
                                "tier": "kraken_unit_tier", "legs": "kraken_unit_legs",
                                "kaiju_status": "kraken_unit_kaiju_status", "blast_status": "kraken_unit_blast_status",
                                "kaiju_tier": "kaiju_only_tier", "kaiju_legs": "kaiju_only_legs",
                                "kaiju_kraken_status": "kaiju_only_kraken_status",
                                "kaiju_blast_status": "kaiju_only_blast_status"})
    long["kaiju_own_reads"] = long.kaiju_own_reads.astype("Int64")
    long.insert(3, "taxon_name", long.taxon_id.map(names))
    long["rank"] = rank
    order = list(TISSUES.values())
    atlas["tissue"] = pd.Categorical(atlas.tissue, order, ordered=True)
    atlas = atlas.sort_values(["tissue", "prevalence", "mean_rel_abundance"],
                              ascending=[True, False, False])
    cols = ["tissue", "n_samples", "rank", "taxon_id", "taxon_name", "kraken_db_name", "n_detected", "prevalence",
            "prevalence_ci95_low", "prevalence_ci95_high", "class", "flags", "abundance_interpretable", "mean_rel_abundance",
            "median_rel_abundance_when_detected", "max_rel_abundance", "median_reads_when_detected",
            "n_detected_rule", "n_double", "n_double_kraken_kaiju", "n_double_kraken_blast", "n_single",
            "n_blast_no_close_hit", "n_blast_no_hit"]
    if args.kaiju_detections == "include":
        cols += ["share_reads_kaiju", "sum_kraken_reads", "sum_kaiju_extra_reads", "sum_kaiju_noise_reads_excluded",
                 "n_blast_approved", "prevalence_blast_approved",
                 "n_detected_kraken_triple", "n_detected_by_kaiju", "n_merged_only", "n_blast_contradicts",
                 "n_without_kraken_rule", "n_kaiju_only_triple", "n_kaiju_only_double", "n_kaiju_only_single",
                 "n_kaiju_only_pending"]
    atlas = atlas[cols]

    matrix = (d[d.detected].pivot_table(index="sample_code", columns="taxon_id",
                                        values="rel_abundance", fill_value=0.0))
    matrix = matrix.reindex(md.sample_code, fill_value=0.0)
    matrix.columns = [f"{names[t]} [{t}]" for t in matrix.columns]
    per_sample = pd.DataFrame({
        "microbial_reads": total.reindex(md.sample_code).fillna(0).astype(int),
        **({"microbial_reads_merged": merged_total.reindex(md.sample_code).fillna(0).astype(int)}
           if args.kaiju_detections == "include" else {}),
        "taxa_detected": d[d.detected].groupby("sample_code").size().reindex(md.sample_code).fillna(0).astype(int),
    })
    return atlas, matrix, per_sample, tr, long


# --------------------------------------------------------------------------- figures
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "legend.title_fontsize": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 0,
    "svg.fonttype": "none",       # text stays text in the SVG, editable in Illustrator/Inkscape
    "pdf.fonttype": 42,
})
NOT_DETECTED = "#e1e0d9"


def style_axes(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2)
    ax.xaxis.label.set_color(INK2)


def save(fig, stem: Path):
    fig.savefig(stem.with_suffix(".svg"), facecolor=SURFACE, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def tissue_labels(md, sep="\n"):
    """Tissue label with n. A tissue whose samples come mostly from the batch
    flowcells says so: on those runs Brevundimonas/Agrobacterium make up about
    half of the reads (foot on those runs: 59% Brevundimonas vs 0.2% elsewhere),
    which also pushes real taxa below the detection rule, so its profile is not
    comparable with the other tissues (16 of 17 mantle samples)."""
    n = md.groupby("tissue").size()
    k = md[md.flowcell.isin(BATCH_FLOWCELLS)].groupby("tissue").size()
    lab = {}
    for t in TISSUES.values():
        extra = ", WGA" if t == "haemolymph" else ""
        if k.get(t, 0) > n.get(t, 0) / 2:
            extra += f";{sep}{k[t]} from contaminated runs" if sep == " " else f";\n{k[t]} from\ncontaminated\nruns"
        lab[t] = f"{t.capitalize()}{sep}(n = {n.get(t, 0)}{extra})"
    return lab


FLAG_NOTE = "Grey name: flagged (batch, host noise, animal DNA, WGA virus,\nreagent list, human-associated, origin or name unverified).\nDark name: no flag raised; evidence is the bar."


def flag_patch():
    return matplotlib.patches.Patch(facecolor="none", edgecolor="none", label=FLAG_NOTE)


KAIJU_NOTE = "* Mostly detected through Kaiju's reads (protein level);\nhollow dot: most of its reads come from Kaiju."


def kaiju_marks(rows: pd.DataFrame) -> dict:
    """taxon_id -> '*' when at least half of its detections in these rows do not
    pass Kraken2's own rule, i.e. exist through Kaiju's reads (v5). Empty for v4."""
    if "n_without_kraken_rule" not in rows.columns:
        return {}
    g = rows.groupby("taxon_id")[["n_without_kraken_rule", "n_detected"]].sum()
    return {t: "*" for t in g.index[g.n_without_kraken_rule >= 0.5 * g.n_detected]}


def grey_flagged(labels, tids, flags):
    for lbl, t in zip(labels, tids):
        if flags.get(t, ""):
            lbl.set_color(MUTED)


def italic_names(texts, keep_roman=("Other",)):
    for tx in texts:
        if tx.get_text() not in keep_roman:
            tx.set_fontstyle("italic")


def heatmap(atlas, md, rank, args, out: Path):
    tissues = list(TISSUES.values())
    wide = atlas.pivot_table(index="taxon_id", columns="tissue", values="prevalence",
                             observed=False).reindex(columns=tissues).fillna(0)
    abund = atlas.pivot_table(index="taxon_id", columns="tissue", values="mean_rel_abundance",
                              observed=False).reindex(columns=tissues).fillna(0)
    pick = set()
    for t in tissues:
        pick.update(atlas[(atlas.tissue == t) & (atlas.n_detected >= args.min_samples)]
                    .head(args.heatmap_per_tissue).taxon_id)
    wide = wide.loc[sorted(pick, key=lambda i: (-wide.loc[i].mean(), -abund.loc[i].mean()))]
    names = atlas.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name

    vals = np.ma.masked_equal(wide.values * 100, 0)
    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ[1:])
    cmap.set_bad(NOT_DETECTED)
    width = (100 if rank == "genus" else 120) * MM
    fig, ax = plt.subplots(figsize=(width, 3.3 * MM * len(wide) + 18 * MM), facecolor=SURFACE)
    im = ax.imshow(vals, cmap=cmap, vmin=0, vmax=100, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(tissues)), [tissue_labels(md)[t] for t in tissues])
    ax.xaxis.tick_top()
    mark = kaiju_marks(atlas)
    ax.set_yticks(range(len(wide)), [names[i] + mark.get(i, "") for i in wide.index], fontstyle="italic")
    ax.set_xticks(np.arange(-.5, len(tissues)), minor=True)
    ax.set_yticks(np.arange(-.5, len(wide)), minor=True)
    ax.grid(which="minor", color=SURFACE, linewidth=1.2)
    ax.tick_params(which="both", length=0, colors=INK2)
    for s in ax.spines.values():
        s.set_visible(False)
    flags = atlas.drop_duplicates("taxon_id").set_index("taxon_id")["flags"].to_dict()
    grey_flagged(ax.get_yticklabels(), wide.index, flags)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, aspect=25, shrink=0.6, anchor=(0, 1))
    cb.set_label("Prevalence (%)", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=INK2, length=0)
    handles = [matplotlib.patches.Patch(color=NOT_DETECTED, label="Not detected"), flag_patch()]
    if mark:
        handles.append(matplotlib.patches.Patch(facecolor="none", edgecolor="none", label=KAIJU_NOTE.split("\n")[0]))
    cb.ax.legend(handles=handles,
                 loc="upper left", bbox_to_anchor=(-0.4, -0.04), frameon=False, handlelength=1,
                 handleheight=1, labelcolor=INK2)
    save(fig, out / f"prevalence_heatmap_{rank}")


def composition(atlas, md, rank, out: Path):
    """Mean composition per tissue, split into: the top unflagged taxa, other
    unflagged taxa, flagged taxa (one grey block), and reads below the detection
    rule. Flagged genera make up most of many samples, so they get their own
    block instead of competing with real taxa for colours."""
    tissues = [t for t in TISSUES.values() if t not in ABUNDANCE_NOT_SHOWN]
    a = atlas[atlas.tissue.isin(tissues)].copy()
    a["flagged"] = a["flags"].fillna("") != ""
    # v5: merged Kraken2 + Kaiju reads over one denominator, so the stack stays <= 100%.
    v5 = "share_reads_kaiju" in a.columns
    col = "mean_rel_abundance"
    abund = a.pivot_table(index="taxon_id", columns="tissue", values=col,
                          observed=False).reindex(columns=tissues).fillna(0)
    names = a.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    flagged = a.drop_duplicates("taxon_id").set_index("taxon_id").flagged
    clean = abund[~flagged.reindex(abund.index).fillna(False)]
    top = clean.mean(axis=1).sort_values(ascending=False).head(len(SERIES) - 1).index
    fig, ax = plt.subplots(figsize=(183 * MM, 14 * MM * len(tissues) + 13 * MM), facecolor=SURFACE)
    style_axes(ax)
    y = np.arange(len(tissues))[::-1]
    left = np.zeros(len(tissues))
    kw = dict(height=0.66, edgecolor=SURFACE, linewidth=0.8)
    for colour, tid in zip(SERIES, top):
        v = abund.loc[tid].values * 100
        ax.barh(y, v, left=left, color=colour, label=names[tid], **kw)
        left += v
    other = clean.drop(index=top).sum().values * 100
    ax.barh(y, other, left=left, color=OTHER, label="Other unflagged taxa", **kw)
    left += other
    flg = abund[flagged.reindex(abund.index).fillna(False)].sum().values * 100
    ax.barh(y, flg, left=left, color=SURFACE, hatch="////", **(kw | {"edgecolor": MUTED}),
            label="Flagged taxa")
    left += flg
    ax.barh(y, 100 - left, left=left, color=NOT_DETECTED, label="Below detection rule", **kw)
    ax.set_yticks(y, [tissue_labels(md, sep=" ")[t] for t in tissues])
    ax.set_xlim(0, 100)
    ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel("Mean relative abundance (%), Kraken2 + Kaiju reads" if v5 else "Mean relative abundance (%)")
    ax.spines["left"].set_visible(False)
    leg = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, labelcolor=INK2,
                    handlelength=1, handleheight=1)
    italic_names(leg.get_texts()[:len(top)], keep_roman=())
    save(fig, out / f"composition_{rank}")


def tissue_card(atlas, md, tissue, rank, args, out: Path):
    t = atlas[(atlas.tissue == tissue) & (atlas.n_detected >= args.min_samples)].head(args.card_top).iloc[::-1]
    if t.empty:
        return
    y = np.arange(len(t))
    p = t.prevalence.values * 100
    err = np.clip([p - t.prevalence_ci95_low.values * 100, t.prevalence_ci95_high.values * 100 - p], 0, None)
    ra = t.mean_rel_abundance.values * 100

    show_ra = tissue not in ABUNDANCE_NOT_SHOWN   # WGA: prevalence only
    if show_ra:
        fig, (a1, a2) = plt.subplots(1, 2, sharey=True, figsize=(120 * MM, 3.4 * MM * len(t) + 16 * MM),
                                     gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.16},
                                     facecolor=SURFACE)
    else:
        fig, a1 = plt.subplots(figsize=(78 * MM, 3.4 * MM * len(t) + 16 * MM), facecolor=SURFACE)
        a2 = None
    for ax in [a for a in (a1, a2) if a is not None]:
        style_axes(ax)
        ax.xaxis.grid(True, color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)
    a1.barh(y, p, color=SERIES[0], height=0.68, label="Prevalence")
    a1.errorbar(p, y, xerr=err, fmt="none", ecolor=INK, elinewidth=0.6, capsize=1.2,
                capthick=0.6, label="95% CI")
    a1.axvline(args.core * 100, color=SERIES[1], linewidth=0.8, label=f"Core (≥{args.core*100:g}%)")
    a1.set_xlim(0, 100)
    a1.set_xticks(range(0, 101, 25))
    a1.set_xlabel("Prevalence (%)")
    mark = kaiju_marks(t)
    a1.set_yticks(y, [n + mark.get(i, "") for n, i in zip(t.taxon_name, t.taxon_id)], fontstyle="italic")
    grey_flagged(a1.get_yticklabels(), list(t.taxon_id), dict(zip(t.taxon_id, t["flags"])))
    a1.set_ylim(-0.7, len(t) - 0.3)

    if not show_ra:
        h1, l1 = a1.get_legend_handles_labels()
        want = ["Prevalence", "95% CI", f"Core (≥{args.core*100:g}%)", FLAG_NOTE]
        lookup = dict(zip(l1, h1)) | {FLAG_NOTE: flag_patch()}
        if mark:
            note = KAIJU_NOTE.split("\n")[0]
            want.append(note)
            lookup[note] = matplotlib.patches.Patch(facecolor="none", edgecolor="none", label=note)
        leg = a1.legend([lookup[k] for k in want], want, title=tissue_labels(md, sep=" ")[tissue],
                        loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, labelcolor=INK2,
                        alignment="left", handlelength=1.2)
        leg.get_title().set_color(INK)
        save(fig, out / f"{tissue}_{rank}")
        return
    hollow = (t.share_reads_kaiju.values >= 0.5) if "share_reads_kaiju" in t.columns else np.zeros(len(t), bool)
    a2.scatter(ra[~hollow], y[~hollow], s=10, color=SERIES[0], edgecolors=SURFACE, linewidths=0.6, zorder=3,
               label="Mean relative\nabundance")
    if hollow.any():
        a2.scatter(ra[hollow], y[hollow], s=10, facecolors=SURFACE, edgecolors=SERIES[0], linewidths=0.8, zorder=3)
    a2.set_xscale("log")
    a2.set_xlim(ra[ra > 0].min() / 1.6, ra.max() * 1.6)
    a2.xaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
    a2.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    a2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a2.tick_params(axis="x", which="minor", length=1.5, width=0.4, colors=AXIS)
    a2.set_xlabel("Mean relative abundance (%)" + ("\nKraken2 + Kaiju reads" if "share_reads_kaiju" in t.columns else ""))
    a2.spines["left"].set_visible(False)
    a2.tick_params(axis="y", left=False)

    h1, l1 = a1.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    want = ["Prevalence", "95% CI", f"Core (≥{args.core*100:g}%)", "Mean relative\nabundance", FLAG_NOTE]
    lookup = dict(zip(l1 + l2, h1 + h2)) | {FLAG_NOTE: flag_patch()}
    if mark or hollow.any():
        want.append(KAIJU_NOTE)
        lookup[KAIJU_NOTE] = matplotlib.patches.Patch(facecolor="none", edgecolor="none", label=KAIJU_NOTE)
    leg = a2.legend([lookup[k] for k in want], want, title=tissue_labels(md, sep=" ")[tissue],
                    loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, labelcolor=INK2,
                    alignment="left", handlelength=1.2)
    leg.get_title().set_color(INK)
    save(fig, out / f"{tissue}_{rank}")


# --------------------------------------------------------------------------- main
def main() -> int:
    args = parse_args()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = Path(args.out)
    build = out / f".build_{stamp}"
    tabs, figs, prov = build / "tables", build / "figures", build / "provenance"
    for d in (tabs, figs, prov):
        d.mkdir(parents=True)

    md, counts = load(args)
    conf = load_confirmation(md)
    kaiju = load_kaiju(md, counts, args)
    extra = load_kaiju_extra(md, counts, args)
    # Every Kraken2 report used must match the checksum taken on the node that made
    # it (results/provenance/MD5SUMS.*), so a copy error cannot reach the atlas.
    expected = {}
    for m in (RESULTS / "provenance").glob("MD5SUMS.slurm-*"):
        for line in m.read_text().splitlines():
            h, f = line.split(None, 1)
            if f.startswith("./conf_0.05/05_kraken2/"):
                expected[f.rsplit("/", 1)[1]] = h
    used = {s: hashlib.md5((KRAKEN_IN / f"{s}.kraken2.report").read_bytes()).hexdigest() for s in md.sample_code}
    bad = [s for s, h in used.items() if expected.get(f"{s}.kraken2.report") != h]
    if bad:
        shutil.rmtree(build)
        sys.exit(f"REFUSING: {len(bad)} Kraken2 report(s) do not match the node checksums: {bad[:5]}")
    chosen = (RESULTS / "provenance" / "CHOSEN_CONFIDENCE").read_text().strip()
    if chosen != "0.05":
        shutil.rmtree(build)
        sys.exit(f"REFUSING: results/05_kraken2 was promoted at confidence {chosen}, this atlas expects 0.05")
    samples = md[["sample_code", "tissue", "dna_prep", "country_name", "location_name",
                  "sampling_year", "individual", "flowcell", "nonhost_pairs"]].sort_values(["tissue", "sample_code"])

    summaries = []
    workbook = {}
    for rank, min_ra in (("genus", args.genus_min_ra), ("species", args.species_min_ra)):
        atlas, matrix, per_sample, conf_tab, long = per_rank(counts, md, rank, min_ra, args, conf, kaiju, extra)
        atlas.to_csv(tabs / f"atlas_{rank}.tsv", sep="\t", index=False, float_format="%.6g")
        conf_tab.to_csv(tabs / f"confirmation_{rank}_by_tissue.tsv", sep="\t", index=False, float_format="%.4g")
        long.to_csv(tabs / f"detections_{rank}_long.tsv", sep="\t", index=False, float_format="%.6g")
        wide = atlas.pivot_table(index=["taxon_id", "taxon_name"], columns="tissue", values="prevalence",
                                 observed=False).reindex(columns=list(TISSUES.values())).fillna(0)
        wide = wide.loc[wide.mean(axis=1).sort_values(ascending=False).index]
        wide.to_csv(tabs / f"prevalence_{rank}_by_tissue.tsv", sep="\t", float_format="%.4f")
        matrix.to_csv(tabs / f"rel_abundance_{rank}_per_sample.tsv", sep="\t", float_format="%.6g")
        samples = samples.merge(per_sample.add_prefix(f"{rank}_"), left_on="sample_code",
                                right_index=True, how="left")
        heatmap(atlas, md, rank, args, figs)
        composition(atlas, md, rank, figs)
        for t in TISSUES.values():
            tissue_card(atlas, md, t, rank, args, figs)
            workbook[f"{t}_{rank}"] = atlas[atlas.tissue == t].drop(columns=["tissue", "rank"])
        s = atlas.groupby(["tissue", "class"], observed=False).size().unstack(fill_value=0)
        s["detected_total"] = s.sum(axis=1)
        s.insert(0, "rank", rank)
        summaries.append(s.reset_index())

    samples.to_csv(tabs / "samples.tsv", sep="\t", index=False)
    summary = pd.concat(summaries)
    summary.to_csv(tabs / "summary_counts.tsv", sep="\t", index=False)
    with pd.ExcelWriter(build / "atlas_healthy_tissues.xlsx") as xw:
        summary.to_excel(xw, sheet_name="summary", index=False)
        samples.to_excel(xw, sheet_name="samples", index=False)
        for name, df in workbook.items():
            df.to_excel(xw, sheet_name=name[:31], index=False)

    (prov / "inputs.md5").write_text("".join(f"{h}  {KRAKEN_IN / (s + '.kraken2.report')}\n" for s, h in sorted(used.items()))
                                     + f"{sha256(TABLES_IN / 'sample_metadata.tsv')}  sha256 {TABLES_IN / 'sample_metadata.tsv'}\n")
    params = vars(args) | {
        "built_utc": stamp,
        "input": str(RESULTS),
        "kraken2_reports_verified_against_node_md5": len(used),
        "classifier": "Kraken2 2.17.1 standard-16 (20250402), confidence 0.05, clade counts (not Bracken); "
                      "Homo (9606/9605) excluded",
        "reads": "results/04_dedup re-trimmed (fastp, TruSeq adapters, poly-G, >=50 bp, low complexity) and "
                 "re-screened against C. edule V1.2 + xbCerEdul1.1 primary + alternate (reference/host_v2)",
        "script_sha256": sha256(Path(__file__)),
        "python": sys.version.split()[0],
        "detection": ("Kraken2 v3 rule AND confirmation tier in --confirmed-tiers, OR a Kaiju detection under "
                      "the same rule (no confirmation needed), OR the merged Kraken2+Kaiju counts pass the rule "
                      "for a taxon that is not a Kraken2 detection"
                      if args.kaiju_detections == "include" else
                      "v3 rule AND confirmation tier in --confirmed-tiers (verification_v3)"),
        "confirmation_table": str(CONFIRM),
        "confirmation_md5": hashlib.md5(CONFIRM.read_bytes()).hexdigest(),
        "confirmation_params": json.loads((CONFIRM_DIR / "params.json").read_text()),
    }
    if args.kaiju_detections == "include":
        params |= {
            "kaiju_units": str(KAIJU_UNITS),
            "kaiju_units_md5": hashlib.md5(KAIJU_UNITS.read_bytes()).hexdigest(),
            "kaiju_units_params": json.loads((V3 / "units" / "kaiju_units.params.json").read_text()),
            "reads": "read-level merge: Kraken2 call, else Kaiju call (verification_v3/units/kaiju_extra_counts.tsv)",
            "kaiju_extra_params": json.loads((V3 / "units" / "kaiju_extra.params.json").read_text()),
            "kaiju_confirmation_table": str(CONFIRM_K) if CONFIRM_K.is_file() else "pending",
            "kaiju_confirmation_md5": hashlib.md5(CONFIRM_K.read_bytes()).hexdigest() if CONFIRM_K.is_file() else "",
        }
    (prov / "params.json").write_text(json.dumps(params, indent=2) + "\n")
    shutil.copy2(__file__, prov / "make_atlas_v5.py")
    try:
        env = subprocess.run(["conda", "list", "-p", sys.prefix, "--explicit"], capture_output=True,
                             text=True, timeout=120).stdout
    except (OSError, subprocess.TimeoutExpired):
        env = ""
    (prov / "environment.txt").write_text(env or f"python {sys.version}\n")

    for sub in ("tables", "figures", "provenance", "atlas_healthy_tissues.xlsx"):
        target = out / sub
        if target.exists():
            old = out / ".previous" / stamp / sub
            old.parent.mkdir(parents=True, exist_ok=True)
            target.rename(old)
        (build / sub).rename(target)
    build.rmdir()
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
