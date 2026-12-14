#!/bin/bash
# ------------------------------------------------------------------------------
# 10_post.sbatch
# Purpose: Run 08_rescue_counts.py and 09_delta_atlas.py after the GTDB
#          classification.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && sbatch scripts/10_post.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/10_post.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=t8_post
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=03:00:00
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
export ROOT=${COCKLE_ROOT} JOBS=8
PY="${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin/python -I"
S=$ROOT/analysis_20261016/E_gtdb/scripts


$PY $S/08_rescue_counts.py
echo "[$(date '+%F %T')] counts done"
$PY $S/09_delta_atlas.py
echo "[$(date '+%F %T')] delta done"
