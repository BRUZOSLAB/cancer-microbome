#!/bin/bash
# ------------------------------------------------------------------------------
# 05_dl_meta.sbatch
# Purpose: Download the GTDB r226 bac120/ar53 metadata and check their md5.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && sbatch scripts/05_dl_meta.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/05_dl_meta.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=t8_meta
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/E_gtdb/logs/%x_%j.out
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
D=${COCKLE_ROOT}/analysis_20261016/E_gtdb/db/gtdb_r226_metadata; mkdir -p $D; cd $D
B=https://data.gtdb.ecogenomic.org/releases/release226/226.0
for f in VERSION.txt MD5SUM.txt ar53_metadata_r226.tsv.gz bac120_metadata_r226.tsv.gz; do
  curl -sS --retry 5 -C - -o $f $B/$f || curl -sS --retry 5 -o $f $B/$f
done
grep -E 'metadata_r226.tsv.gz' MD5SUM.txt | sed 's#\./##' | md5sum -c - | tee md5check.txt
date '+%F %T' > DOWNLOADED
