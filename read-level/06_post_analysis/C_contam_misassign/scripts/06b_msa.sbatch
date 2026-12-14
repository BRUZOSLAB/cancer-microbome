#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 06b_msa.sbatch
# Purpose: protein-level msa/p57 search in the Renibacterium-assigned reads.
#          tblastn of refs/msa_test/queries.faa (4 msa/p57 records + 7
#          housekeeping controls of R. salmoninarum) against both mates of
#          every Renibacterium read set in readlevel/ (and one Leclercia set as
#          a negative control). tblastn finds divergent homologues (~40% aa
#          identity) that read mapping would miss.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch scripts/06b_msa.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/06b_msa.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 06b_msa.sbatch - protein-level msa/p57 search in the Renibacterium-assigned reads.
# tblastn of refs/msa_test/queries.faa (4 msa/p57 records + 7 housekeeping controls of
# R. salmoninarum) against both mates of every Renibacterium read set in readlevel/
# (and one Leclercia set as a negative control). tblastn finds divergent homologues
# (~40% aa identity) that read mapping would miss.
#SBATCH --job-name=c_msa
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/06b_msa_%j.log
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
C=${COCKLE_ROOT}/analysis_20261016/C_contam_misassign
Q=$C/refs/msa_test/queries.faa
for d in "$C"/readlevel/Renibacterium/* "$C"/readlevel/Leclercia/DNCE17_3657F; do
  [[ -s $d/done ]] || { echo "skip $d (not done)"; continue; }
  W=$(mktemp -d ${SCRATCH_DIR}/c_msa_XXXXXX)
  cat "$d/q_1.fa" <(sed 's/^>\(\S*\)/>\1_2/' "$d/q_2.fa") > "$W/reads.fa"
  makeblastdb -in "$W/reads.fa" -dbtype nucl -out "$W/db" > /dev/null
  tblastn -query "$Q" -db "$W/db" -evalue 1e-5 -max_target_seqs 1000000 -num_threads 4 -seg no \
    -outfmt "6 qseqid sseqid pident length evalue bitscore sstart send" > "$d/msa_tblastn.tsv"
  grep -c '^>' "$W/reads.fa" > "$d/msa_tblastn.nreads"
  rm -rf "$W"
  echo "$d: $(cut -f1 "$d/msa_tblastn.tsv" | sort | uniq -c | tr '\n' ' ')"
done
