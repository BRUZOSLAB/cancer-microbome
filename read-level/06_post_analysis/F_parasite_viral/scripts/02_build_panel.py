#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_build_panel.py
# Purpose: Build panel.fa from refs/raw using refs/download_manifest.tsv.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/02_build_panel.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/02_build_panel.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Build panel.fa from refs/raw using refs/download_manifest.tsv.

Header: >GROUP__ACC__SPECIES__origid   (SPECIES with spaces -> '_')
Writes refs/panel.fa, refs/panel_contigs.tsv and references.tsv (one row per accession).
"""
import gzip, hashlib, os, sys
import pandas as pd

F = os.environ.get("F", (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/F_parasite_viral"))
man = pd.read_csv(f"{F}/refs/download_manifest.tsv", sep="\t")


def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


rows, contigs = [], []
with open(f"{F}/refs/panel.fa", "w") as out:
    for r in man.itertuples():
        sp = r.organism.split(" (")[0].replace(" ", "_").replace(".", "")
        n, L = 0, 0
        for name, s in fasta(f"{F}/refs/raw/{r.file}"):
            s = s.upper()
            hdr = f"{r.group}__{r.accession}__{sp}__{name}"
            out.write(f">{hdr}\n")
            for i in range(0, len(s), 80):
                out.write(s[i:i + 80] + "\n")
            n += 1
            L += len(s)
            contigs.append((hdr, r.group, r.accession, sp, r.role, len(s)))
        acc, ver = r.accession.rsplit(".", 1)
        rows.append(dict(target_group=r.group, organism=r.organism, accession=acc, version=ver,
                         accession_version=r.accession, sequence_type=r.kind, role=r.role,
                         n_sequences=n, total_length_bp=L, source_url=r.source_url,
                         local_file=f"refs/raw/{r.file}", download_date=r.download_date, md5=r.md5))

pd.DataFrame(rows).to_csv(f"{F}/references.tsv", sep="\t", index=False)
pd.DataFrame(contigs, columns=["contig", "group", "accession", "species", "role", "length"]).to_csv(
    f"{F}/refs/panel_contigs.tsv", sep="\t", index=False)
print(len(rows), "accessions", len(contigs), "sequences")
