#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06b_arco.py
# Purpose: NCBI genus x GTDB genus inside Arcobacteraceae (species-cluster
#          votes and genomes).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && python scripts/06b_arco.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/06b_arco.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""06b_arco.py - NCBI genus x GTDB genus inside Arcobacteraceae (species-cluster votes and genomes)."""
import os
import pandas as pd
E = os.environ.get("E", (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/E_gtdb"))
md = pd.read_csv(f"{E}/db/gtdb_r226_metadata/bac120_metadata_r226.tsv.gz", sep="\t", dtype=str,
                 usecols=["accession", "gtdb_taxonomy", "ncbi_taxonomy", "gtdb_representative"])
md = md[md.gtdb_taxonomy.str.contains("f__Arcobacteraceae") | md.ncbi_taxonomy.fillna("").str.contains("f__Arcobacteraceae")]
md["gtdb_family"] = md.gtdb_taxonomy.str.extract(r"f__([^;]*)")[0]
md["gtdb_genus"] = md.gtdb_taxonomy.str.extract(r"g__([^;]*)")[0]
md["gtdb_species"] = md.gtdb_taxonomy.str.extract(r"s__(.*)$")[0]
md["ncbi_genus"] = md.ncbi_taxonomy.fillna("").str.extract(r"g__([^;]*)")[0].replace("", "(none)")
g = md.groupby(["ncbi_genus", "gtdb_family", "gtdb_genus"]).agg(genomes=("accession", "size"),
                                                                species=("gtdb_species", "nunique")).reset_index()
g.sort_values(["ncbi_genus", "genomes"], ascending=[True, False]).to_csv(f"{E}/naming/arcobacteraceae_ncbi_x_gtdb.tsv", sep="\t", index=False)
print(g[g.ncbi_genus.isin(["Arcobacter", "Poseidonibacter", "Aliarcobacter", "Halarcobacter", "Malaciobacter", "Pseudarcobacter", "Marinarcus"])].to_string())
