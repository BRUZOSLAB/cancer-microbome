#!/bin/bash
# ------------------------------------------------------------------------------
# 09_blast_nt.sh
# Purpose: Megablast all extracted reads against NCBI nt (e-value 1e-5, 10
#          targets).
# Inputs:  atlas_validation/blast/query_all.fa; BLAST nt.
# Outputs: atlas_validation/blast/query_all.megablast.tsv.
# Run:     source read-level/config/paths.env && bash read-level/03_verification/01_atlas_validation/scripts/09_blast_nt.sh
# ------------------------------------------------------------------------------
# megablast of all extracted mate-1 reads against local NCBI nt (/slurm-databases/Blast_nt, alias dated 2025-04-09)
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
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/mnt/slurm-406/ahakimzadeh/Alicia_nature_data}")"
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
V=${COCKLE_ROOT}/atlas_validation; B=${CONDA_BASE}/envs/${CONDA_ENV}/bin
export BLASTDB=${DB_DIR}/Blast_nt
$B/blastn -task megablast -db ${DB_DIR}/Blast_nt/nt -query $V/blast/query_all.fa -num_threads 16 \
  -max_target_seqs 10 -evalue 1e-5 \
  -outfmt "6 qseqid sacc staxids sscinames sskingdoms pident length qlen evalue bitscore" \
  -out $V/blast/query_all.megablast.tsv 2> $V/blast/query_all.megablast.err
echo done > $V/blast/query_all.megablast.done
