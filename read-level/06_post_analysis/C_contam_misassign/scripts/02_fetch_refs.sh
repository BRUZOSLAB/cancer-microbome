#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_fetch_refs.sh
# Purpose: download the reference genomes (FASTA + GFF) of
#          refs/references_request.tsv from the NCBI Datasets v2 API into
#          refs/genomes/<accession>/. A "taxon:<id>" query is resolved to that
#          species' RefSeq reference genome (reference_only=true). Writes
#          refs/references.tsv (resolved accession per row). Downloads only; no
#          installs.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && bash scripts/02_fetch_refs.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/02_fetch_refs.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 02_fetch_refs.sh - download the reference genomes (FASTA + GFF) of refs/references_request.tsv
# from the NCBI Datasets v2 API into refs/genomes/<accession>/. A "taxon:<id>" query is
# resolved to that species' RefSeq reference genome (reference_only=true).
# Writes refs/references.tsv (resolved accession per row). Downloads only; no installs.
#SBATCH --job-name=c_refs
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/02_fetch_refs_%j.log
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
C=${COCKLE_ROOT}/analysis_20261016/C_contam_misassign
PY=${CONDA_BASE}/envs/${CONDA_ENV}/bin/python
API=https://api.ncbi.nlm.nih.gov/datasets/v2
R=$C/refs; mkdir -p "$R/genomes"
printf "set\trole\tlabel\tquery\taccession\torganism\n" > "$R/references.tsv"
tail -n +2 "$R/references_request.tsv" | while IFS=$'\t' read -r set role label query; do
  if [[ $query == taxon:* ]]; then
    tx=${query#taxon:}
    acc=$(curl -sf "$API/genome/taxon/$tx/dataset_report?filters.reference_only=true&page_size=5" \
          | $PY -I -c 'import sys,json; d=json.load(sys.stdin); r=[x for x in d.get("reports",[]) if x["accession"].startswith("GCF_")]; print(r[0]["accession"] if r else "")')
    [[ -n $acc ]] || { echo "no reference genome for $query" >&2; continue; }
  else
    acc=$query
  fi
  D=$R/genomes/$acc
  if [[ ! -s $D/genome.fna ]]; then
    rm -rf "$D"; mkdir -p "$D"
    for try in 1 2 3; do
      curl -sfL -o "$D/dl.zip" "$API/genome/accession/$acc/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF" && break
      sleep 5
    done
    (cd "$D" && unzip -q -o dl.zip && cat ncbi_dataset/data/$acc/*.fna > genome.fna \
       && { cp ncbi_dataset/data/$acc/genomic.gff genome.gff 2>/dev/null || : ; } \
       && cp ncbi_dataset/data/assembly_data_report.jsonl report.jsonl && rm -rf ncbi_dataset dl.zip README.md md5sum.txt)
  fi
  org=$($PY -I -c 'import sys,json; print((lambda d: d.get("organism",{}).get("organismName") or d.get("organism",{}).get("organism_name",""))(json.loads(open(sys.argv[1]).readline())))' "$D/report.jsonl")
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$set" "$role" "$label" "$query" "$acc" "$org" >> "$R/references.tsv"
  echo "$set $role $acc $org $(grep -c '^>' "$D/genome.fna") contigs, gff: $([[ -s $D/genome.gff ]] && echo yes || echo no)"
done
echo done
