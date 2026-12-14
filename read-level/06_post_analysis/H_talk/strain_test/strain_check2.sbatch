#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# strain_check2.sbatch
# Purpose: Slurm wrapper for strain_check2.py (second strain check with more
#          genera).
# Inputs:  those of strain_check2.py
# Outputs: those of strain_check2.py
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && sbatch strain_test/strain_check2.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_check2.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=h_strain2
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-106
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test/strain_check2_%j.log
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
READS=${COCKLE_ROOT}/results/04_refined
GT=${DB_DIR}/GTDB_tk/r226/release226/skani/database
mkdir -p merged2
python strain_check2.py
