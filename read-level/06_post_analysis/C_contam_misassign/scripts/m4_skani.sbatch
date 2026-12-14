#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# m4_skani.sbatch
# Purpose: skani search of every bin against the GTDB r226 subset sketch (m0),
#          and skani dist against this folder's NCBI reference genomes
#          (refs/references.tsv).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch scripts/m4_skani.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m4_skani.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# m4_skani.sbatch - skani search of every bin against the GTDB r226 subset sketch (m0), and
# skani dist against this folder's NCBI reference genomes (refs/references.tsv).
#SBATCH --job-name=c_skani
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/m4_skani_%j.log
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
C=${COCKLE_ROOT}/analysis_20261016/C_contam_misassign
M=$C/mags
awk -F'\t' 'NR>1{print $5}' "$C/refs/references.tsv" | sort -u | sed "s|^|$C/refs/genomes/|; s|$|/genome.fna|" > "$M/ncbi_refs.txt"
for D in "$M"/*/; do
  [[ -s $D/bin.fa ]] || continue
  skani search "$D/bin.fa" -d "$M/gtdb_sketch" -t 4 -n 10 > "$D/skani_gtdb.tsv" 2> "$D/skani_gtdb.log" || true
  skani dist -q "$D/bin.fa" --rl "$M/ncbi_refs.txt" -t 4 -n 10 > "$D/skani_ncbi.tsv" 2> "$D/skani_ncbi.log" || true
  echo "$D $(wc -l < "$D/skani_gtdb.tsv") $(wc -l < "$D/skani_ncbi.tsv")"
done
