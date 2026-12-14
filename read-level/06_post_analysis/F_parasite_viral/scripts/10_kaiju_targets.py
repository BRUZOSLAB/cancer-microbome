#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 10_kaiju_targets.py
# Purpose: Independent cross-check: Kaiju (nr_euk, protein) read pairs per
#          sample assigned to the target genera.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/10_kaiju_targets.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/10_kaiju_targets.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Independent cross-check: Kaiju (nr_euk, protein) read pairs per sample assigned to the target genera."""
import os, re
import pandas as pd
ROOT = os.environ.get("ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
F = f"{ROOT}/analysis_20261016/F_parasite_viral"
PAT = {"Perkinsus": r"^Perkinsus", "Marteilia": r"^Marteilia", "Haplosporidia": r"^(?:Haplosporidium|Minchinia|Urosporidium|Haplosporida|Haplosporidian)",
       "Mikrocytos": r"^(?:Mikrocytos|Paramikrocytos)", "Bonamia": r"^Bonamia", "BiIV1": r"[Ii]ridovir", "OsHV-1": r"(?:Ostreid herpesvirus|Malacoherpes)"}
md = pd.read_csv(f"{ROOT}/results/09_tables/sample_metadata.tsv", sep="\t")
rows = []
for s in md.sample_code:
    k = pd.read_csv(f"{ROOT}/results/07_kaiju/{s}.kaiju.species.tsv", sep="\t", usecols=["reads", "taxon_name"])
    r = {"sample_code": s}
    for g, p in PAT.items():
        r[f"kaiju_{g}"] = int(k.loc[k.taxon_name.fillna("").str.contains(p, regex=True), "reads"].sum())
    rows.append(r)
pd.DataFrame(rows).to_csv(f"{F}/kaiju_targets_per_sample.tsv", sep="\t", index=False)
d = pd.DataFrame(rows)
print(d.drop(columns="sample_code").agg(["sum", lambda v: (v > 0).sum(), lambda v: (v >= 10).sum()]))
