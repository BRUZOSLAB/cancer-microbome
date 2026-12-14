#!/bin/bash
# ------------------------------------------------------------------------------
# run_prev_slurm101.sbatch
# Purpose: slurm-406 drained (Kill task failed, 2026-11-02): staged copy on
#          slurm-101; results copied back to slurm-406.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && sbatch scripts/run_prev_slurm101.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/run_prev_slurm101.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=prev_sens
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-101
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/A_stats_depth
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/A_stats_depth/logs/prev_sens_%j.log
# slurm-406 drained (Kill task failed, 2026-11-02): staged copy on slurm-101; results copied back to slurm-406.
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=${CONDA_BASE}/envs/${CONDA_ENV}/bin/python
$PY -u scripts/06_prevalence_sensitivity.py
$PY -u scripts/07_prevalence_evaluate.py
