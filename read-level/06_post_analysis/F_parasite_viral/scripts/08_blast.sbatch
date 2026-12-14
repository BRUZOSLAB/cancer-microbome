#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 08_blast.sbatch
# Purpose: BLAST the stringent-filter subsample (<=30 mates per sample x
#          target) against NCBI nt.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && sbatch scripts/08_blast.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/08_blast.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --job-name=F_blast
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/F_parasite_viral/logs/%x_%j.log
# BLAST the stringent-filter subsample (<=30 mates per sample x target) against NCBI nt.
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
DB_DIR="${DB_DIR:-/slurm-databases}"
export ROOT=${COCKLE_ROOT} F=${COCKLE_ROOT}/analysis_20261016/F_parasite_viral
B=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
mkdir -p $F/blast
export BLASTDB=${DB_DIR}/Blast_nt
$B/blastn -task megablast -db ${DB_DIR}/Blast_nt/nt -query $F/passing_mates.fa \
  -outfmt "6 qseqid sseqid pident length evalue bitscore staxids sscinames sskingdoms" \
  -max_target_seqs 20 -evalue 1e-10 -num_threads ${SLURM_CPUS_PER_TASK} -out $F/blast/passing_mates.nt.tsv
$B/python -I $F/scripts/09_blast_verdicts.py
echo OK
