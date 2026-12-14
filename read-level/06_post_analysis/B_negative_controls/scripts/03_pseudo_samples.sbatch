#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 03_pseudo_samples.sbatch
# Purpose: REPS=<n> sbatch 03_pseudo_samples.sbatch (default 200 replicates of
#          the 563 matched pseudo-samples)
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && sbatch scripts/03_pseudo_samples.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/03_pseudo_samples.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# REPS=<n> sbatch 03_pseudo_samples.sbatch   (default 200 replicates of the 563 matched pseudo-samples)
#SBATCH --job-name=B_pseudo
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/B_negative_controls
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/B_negative_controls/logs/pseudo_%j.out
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
export A_ROOT=${COCKLE_ROOT} OMP_NUM_THREADS=1
/usr/bin/time -v ${CONDA_BASE}/envs/${CONDA_ENV}/bin/python scripts/03_pseudo_samples.py
