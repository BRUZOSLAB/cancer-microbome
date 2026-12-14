#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06_naming.py
# Purpose: T8(d): map the atlas genera (NCBI taxids) to GTDB R226 genera.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/06_naming.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/06_naming.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""06_naming.py - T8(d): map the atlas genera (NCBI taxids) to GTDB R226 genera.

Inputs (read-only):
  atlas/tables/atlas_genus.tsv                    430 tissue x genus rows, NCBI taxids
  verification_v3/taxonomy/taxdump_20260928       the atlas's NCBI taxonomy
  E_gtdb/db/gtdb_r226_metadata/{bac120,ar53}_metadata_r226.tsv.gz
                                                  every GTDB R226 genome (reps and members):
                                                  ncbi_taxid, ncbi_taxonomy, gtdb_taxonomy

Method. Each GTDB genome's ncbi_taxid is resolved through the atlas taxdump (merged.dmp)
and walked up to its NCBI genus (or to Arcobacteraceae 2808963, merged as in the atlas).
Each GTDB species cluster takes the NCBI genus of most of its genomes and is one vote
NCBI genus -> GTDB genus (raw genome votes are reported too). A second key, the genus name
in the genome's own ncbi_taxonomy string (NCBI as GTDB saw it, early 2025), is
used as a fallback and as a consistency check.

Classes per atlas genus:
  one_to_one     >= 90% of its species clusters in one GTDB genus of the same name, no inflow
  otherwise a '+'-joined list of:
  suffix         the main GTDB genus is the name with a suffix (_A, _B ...), e.g. Pseudomonas_E
  renamed        the main GTDB genus has another name ('Candidatus' and atlas notes ignored)
  split          >1 GTDB genus holds >= 10% (and >= 2) of its species clusters
  merged_in      the main GTDB genus takes >= 10% (and >= 2) of its species clusters from
                 other NCBI genera (many-to-one: GTDB lumps)
  split+merged   both
  minor_spill    main share < 90% without a second GTDB genus reaching the split threshold
  not_in_gtdb    no GTDB genome (viruses, eukaryotes, or genera without a genome in R226)
"""
import gzip
import os
import re
from collections import Counter, defaultdict

import pandas as pd

ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
E = f"{ROOT}/analysis_20261016/E_gtdb"
V = f"{ROOT}/verification_v3"
MD = f"{E}/db/gtdb_r226_metadata"
ARCO = "2808963"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()

parent, rank, name = {}, {}, {}
with open(f"{TAXDIR}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        parent[f[0]], rank[f[0]] = f[1], f[2]
with open(f"{TAXDIR}/names.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        if f[3].startswith("scientific name"):
            name[f[0]] = f[1]
merged = {}
with open(f"{TAXDIR}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[f[0]] = f[1].split("\t")[0]
name_to_genus = defaultdict(set)
for t, r in rank.items():
    if r == "genus":
        name_to_genus[name.get(t, "")].add(t)
_g = {}


def ncbi_genus(t):
    if t in _g:
        return _g[t]
    x, lin = merged.get(t, t), []
    while x in parent:
        lin.append(x)
        if parent[x] == x:
            break
        x = parent[x]
    g = ARCO if ARCO in lin else next((y for y in lin if rank.get(y) == "genus"), None)
    _g[t] = g
    return g


def domain_of(t):
    x = merged.get(str(t), str(t))
    while x in parent and parent[x] != x:
        if x in ("2", "2157", "10239", "2759"):
            return {"2": "Bacteria", "2157": "Archaea", "10239": "Viruses", "2759": "Eukaryota"}[x]
        x = parent[x]
    return "unknown"


rows = []
for f in ("bac120_metadata_r226.tsv.gz", "ar53_metadata_r226.tsv.gz"):
    df = pd.read_csv(f"{MD}/{f}", sep="\t", dtype=str,
                     usecols=["accession", "gtdb_representative", "gtdb_taxonomy", "ncbi_taxid", "ncbi_taxonomy"])
    rows.append(df)
md = pd.concat(rows, ignore_index=True)
n_genomes = len(md)
tax = md.gtdb_taxonomy.str.split(";", expand=True)
md["gtdb_family"] = tax[4].str.replace("f__", "", regex=False)
md["gtdb_genus"] = tax[5].str.replace("g__", "", regex=False)
md["gtdb_lineage_to_genus"] = tax[[0, 1, 2, 3, 4, 5]].agg(";".join, axis=1)
md["ncbi_genus_by_taxid"] = md.ncbi_taxid.fillna("").map(lambda t: ncbi_genus(t) if t else None)
ncbi_g_name = md.ncbi_taxonomy.fillna("").str.extract(r"g__([^;]*)")[0].fillna("")
ncbi_f_name = md.ncbi_taxonomy.fillna("").str.extract(r"f__([^;]*)")[0].fillna("")
md["ncbi_genus_by_name"] = [
    (ARCO if fam == "Arcobacteraceae" else
     (next(iter(name_to_genus[g])) if len(name_to_genus.get(g, ())) == 1 else None))
    for g, fam in zip(ncbi_g_name, ncbi_f_name)]
md["ncbi_genus"] = md.ncbi_genus_by_taxid.fillna(md.ncbi_genus_by_name)
md["is_rep"] = md.gtdb_representative.str.lower().isin(["t", "true"])
agree = (md.ncbi_genus_by_taxid.notna() & md.ncbi_genus_by_name.notna())
key_consistency = (md.ncbi_genus_by_taxid[agree] == md.ncbi_genus_by_name[agree]).mean()

# One vote per GTDB species cluster, not per genome: a species cluster takes the NCBI genus
# held by most of its genomes. Batches of mislabelled MAGs (e.g. 112 GCA_0399* MAGs labelled
# "Marinomonas sp." that GTDB places in Erythrobacter) then cannot outvote the clusters.
md["gtdb_species"] = tax[6].str.replace("s__", "", regex=False)
lab = md[md.ncbi_genus.notna()]
sp_major = (lab.groupby(["gtdb_species", "ncbi_genus"]).size().rename("k").reset_index()
            .sort_values(["gtdb_species", "k"], ascending=[True, False]).drop_duplicates("gtdb_species"))
sp_genus = dict(zip(md.gtdb_species, md.gtdb_genus))
by_ncbi = defaultdict(Counter)       # NCBI genus -> GTDB genus -> n species clusters
by_gtdb = defaultdict(Counter)       # GTDB genus -> NCBI genus -> n species clusters
for sp, ng in zip(sp_major.gtdb_species, sp_major.ncbi_genus):
    by_ncbi[ng][sp_genus[sp]] += 1
    by_gtdb[sp_genus[sp]][ng] += 1
by_ncbi_genomes = defaultdict(Counter)   # raw genome votes, reported alongside
for ng, gg in zip(lab.ncbi_genus, lab.gtdb_genus):
    by_ncbi_genomes[ng][gg] += 1
lineage = dict(zip(md.gtdb_genus, md.gtdb_lineage_to_genus))
fam_of = dict(zip(md.gtdb_genus, md.gtdb_family))


def base(g):
    return re.sub(r"_[A-Z]+$", "", g)


atlas = pd.read_csv(f"{ROOT}/atlas/tables/atlas_genus.tsv", sep="\t", dtype={"taxon_id": str})
uniq = atlas.drop_duplicates("taxon_id")[["taxon_id", "taxon_name", "kraken_db_name"]]
out = []
for t, nm, kn in uniq.itertuples(index=False):
    c = by_ncbi.get(t, Counter())
    n = sum(c.values())
    cg = by_ncbi_genomes.get(t, Counter())
    d = domain_of(t) if t != ARCO else "Bacteria"
    r = dict(ncbi_taxid=t, ncbi_name=nm, kraken_db_name=kn, ncbi_domain=d, n_gtdb_species=n,
             n_gtdb_genomes=sum(cg.values()),
             genome_votes="; ".join(f"{g}:{k}" for g, k in cg.most_common(6)))
    if n == 0:
        r.update(mapping_class="not_in_gtdb", gtdb_genus_main="", main_share=float("nan"),
                 gtdb_genera_all="", gtdb_family_main="", gtdb_lineage_main="", other_ncbi_genera_in_main="",
                 main_inflow_share_other_ncbi=float("nan"), n_gtdb_genera=0, gtdb_name_report="")
        out.append(r)
        continue
    main, nmain = c.most_common(1)[0]
    share = nmain / n
    big = [g for g, k in c.items() if (k / n >= 0.10 and k >= 2) or k / n >= 0.5]
    inflow = by_gtdb[main]
    tot_in = sum(inflow.values())
    other_in = {og: k for og, k in inflow.items() if og != t}
    other_share = sum(other_in.values()) / tot_in
    sib_suffix = any(base(g) == base(main) and g != main for g in by_gtdb) or main != base(main)
    split = len(big) > 1
    merged_in = other_share >= 0.10 and sum(other_in.values()) >= 2
    nm0 = re.sub(r"^Candidatus ", "", name.get(t, nm))
    if t == ARCO:
        cls = "family_entry"
    else:
        flags = []
        if main != nm0:
            flags.append("suffix" if base(main) == nm0 else "renamed")
        if split:
            flags.append("split")
        elif share < 0.90:
            flags.append("minor_spill")
        if merged_in:
            flags.append("merged_in")
        cls = "+".join(flags) if flags else "one_to_one"
    allg = "; ".join(f"{g}:{k}" for g, k in c.most_common(12)) + (" ..." if len(c) > 12 else "")
    oth = "; ".join(f"{name.get(og, 'Arcobacteraceae' if og == ARCO else og)}:{k}"
                    for og, k in sorted(other_in.items(), key=lambda kv: -kv[1])[:8])
    if t == ARCO:
        fams = Counter()
        for g, k in c.items():
            fams[fam_of[g]] += k
        report = "f__" + fams.most_common(1)[0][0] + " (genera: " + ", ".join(g for g, _ in c.most_common()) + ")"
    elif split:
        report = " / ".join(g for g in big)
    else:
        report = main
    r.update(mapping_class=cls, gtdb_genus_main=main, main_share=round(share, 4), gtdb_genera_all=allg,
             n_gtdb_genera=len(c), gtdb_family_main=fam_of[main], gtdb_lineage_main=lineage[main],
             other_ncbi_genera_in_main=oth, main_inflow_share_other_ncbi=round(other_share, 4),
             gtdb_name_report=report)
    out.append(r)
os.makedirs(f"{E}/naming", exist_ok=True)
mp = pd.DataFrame(out)
mp.to_csv(f"{E}/naming/genus_ncbi_to_gtdb_map.tsv", sep="\t", index=False)
cols = ["mapping_class", "gtdb_name_report", "gtdb_genus_main", "main_share", "n_gtdb_genera", "gtdb_family_main",
        "gtdb_genera_all", "other_ncbi_genera_in_main", "main_inflow_share_other_ncbi", "n_gtdb_species",
        "n_gtdb_genomes", "genome_votes", "gtdb_lineage_main"]
res = atlas.merge(mp[["ncbi_taxid"] + cols], left_on="taxon_id", right_on="ncbi_taxid", how="left").drop(columns="ncbi_taxid")
res.insert(0, "gtdb_release", "R226 (v226, released 2025-04-16)")
res.to_csv(f"{E}/atlas_genus_gtdb.tsv", sep="\t", index=False)

# reverse map, used by the rescue to key GTDB genera like the atlas (NCBI genus taxid)
rev = []
for gg, c in by_gtdb.items():
    tot = sum(c.values())
    ng, k = c.most_common(1)[0]
    fam = fam_of.get(gg, "")
    rev.append((gg, fam, ARCO if fam == "Arcobacteraceae" else ng,
                "Arcobacteraceae" if fam == "Arcobacteraceae" else name.get(ng, ng), k / tot, tot, len(c)))
for gg in set(md.gtdb_genus) - set(by_gtdb):
    fam = fam_of.get(gg, "")
    rev.append((gg, fam, ARCO if fam == "Arcobacteraceae" else "", "Arcobacteraceae" if fam == "Arcobacteraceae" else "",
                float("nan"), 0, 0))
pd.DataFrame(rev, columns=["gtdb_genus", "gtdb_family", "ncbi_genus_taxid", "ncbi_genus_name", "majority_share",
                           "n_genomes_with_ncbi_genus", "n_ncbi_genera"]
             ).to_csv(f"{E}/naming/gtdb_to_ncbi_genus.tsv", sep="\t", index=False)

summary = mp.groupby(["ncbi_domain", "mapping_class"]).size().rename("n_genera").reset_index()
summary.to_csv(f"{E}/naming/mapping_class_summary.tsv", sep="\t", index=False)
with open(f"{E}/naming/naming_params.txt", "w") as fh:
    fh.write(f"gtdb genomes in metadata: {n_genomes}\n")
    fh.write(f"genomes with an NCBI genus (taxid or name): {md.ncbi_genus.notna().sum()}\n")
    fh.write(f"taxid-vs-name genus key agreement: {key_consistency:.4f}\n")
    fh.write(f"atlas unique genera: {len(uniq)}; atlas rows: {len(atlas)}\n")
print(open(f"{E}/naming/naming_params.txt").read())
print(summary.to_string())
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 80)
print(mp[mp.mapping_class != "one_to_one"][["ncbi_name", "mapping_class", "gtdb_name_report", "main_share",
                                            "gtdb_genera_all", "other_ncbi_genera_in_main"]].to_string())
