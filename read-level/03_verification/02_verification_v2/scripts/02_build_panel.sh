#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_build_panel.sh
# Purpose: Download the RefSeq reference panel for competitive read mapping
#          (target genera and their neighbors) and index it.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/02_verification_v2/scripts/02_build_panel.sh
# ------------------------------------------------------------------------------
# =============================================================================
# 02_build_panel.sh — reference panel for competitive read mapping
# -----------------------------------------------------------------------------
# NCBI RefSeq reference genomes (datasets --reference), downloaded 2026-09-26:
#   Renibacterium (target) + all Micrococcaceae (its neighbours)
#   all Enterobacteriaceae (Leclercia and its neighbours)
#   all Arcobacteraceae, all Vibrio, all Endozoicomonadaceae (positive controls)
# Writes panel/panel.fa.gz (headers "<accession>|<contig>"), panel/genomes.tsv,
# panel/msa.bed (Renibacterium msa / p57 genes) and panel/panel.sr.mmi.
# =============================================================================
set -euo pipefail
# Paths: from read-level/config/paths.env (source it before running; sbatch
# passes the environment on). The defaults are the original locations.
# slurm-406 sees /mnt/slurm-406/<user> as /scratch/<user>; _here picks the visible one,
# so paths sourced on the login node still work inside jobs on slurm-406.
_here() { local p="$1" q="$1"; [ -e "$p" ] || case "$p" in
  /mnt/slurm-406/*) q="/scratch/${p#/mnt/slurm-406/}" ;; /scratch/*) q="/mnt/slurm-406/${p#/scratch/}" ;; esac
  [ -e "$q" ] && p="$q"; printf '%s' "$p"; }
for _v in COCKLE_ROOT WORK_ROOT READ_LEVEL_DIR RESULTS_DIR ATLAS_DIR ANALYSIS_DIR CAMI_DIR KRAKEN2_DB; do
  if [ -n "${!_v:-}" ]; then export "$_v=$(_here "${!_v}")"; fi
done
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/scratch/ahakimzadeh/Alicia_nature_data}")"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
P=${COCKLE_ROOT}/verification_v2/panel
PY=${COCKLE_ROOT}/envs/atlas/bin/python
cd "$P"
rm -rf unz; mkdir unz
for z in *.zip; do unzip -q -o "$z" -d "unz/${z%.zip}"; done

: > panel.fa
declare -A done_acc   # Renibacterium is also in Micrococcaceae: add each genome once
for fa in unz/*/ncbi_dataset/data/GC*/*.fna; do
  acc=$(basename "$(dirname "$fa")")
  [[ -n ${done_acc[$acc]:-} ]] && continue; done_acc[$acc]=1
  sed "s/^>/>${acc}|/" "$fa" >> panel.fa
done
seqkit fx2tab -n -l -i panel.fa | awk -F'\t' '{split($1,a,"|"); L[a[1]]+=$2} END{for(k in L) print k"\t"L[k]}' > lengths.tsv

$PY - <<'EOF'
import json, glob, re
L = dict(l.split() for l in open("lengths.tsv"))
out = open("genomes.tsv", "w")
out.write("accession\tgroup\torganism\tgenus\ttaxid\tlength\n")
seen = set()
for f in sorted(glob.glob("*.jsonl")):
    grp = f[:-6]
    for line in open(f):
        r = json.loads(line)
        acc = r["accession"]
        if acc in seen or acc not in L:
            continue
        seen.add(acc)
        org = r["organism"]["organism_name"]
        genus = re.sub(r"[\[\]]", "", org.split()[0]) if not org.startswith("Candidatus") else org.split()[1]
        out.write(f"{acc}\t{grp}\t{org}\t{genus}\t{r['organism']['tax_id']}\t{L[acc]}\n")
out.close()
print(len(seen), "genomes;", len(L), "in fasta")
EOF

# msa (major soluble antigen, p57) loci: panel/msa.bed was made beforehand by
# tblastn of the msa1/msa2/p57 proteins (AAX85451.1, AAX85452.1, CAA78165.1)
# against GCF_000018885.1. The RefSeq GFF does not name the gene. Two copies:
# NC_010168.1 111228-112883 and 945119-946774, both at 100% identity.
[[ -s msa.bed ]] || { echo "msa.bed missing" >&2; exit 1; }

gzip -f panel.fa
minimap2 -x sr -t 16 -d panel.sr.mmi panel.fa.gz 2> index.log
rm -rf unz lengths.tsv
echo done > PANEL_DONE
