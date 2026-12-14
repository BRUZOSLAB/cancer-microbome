#!/bin/bash
# ------------------------------------------------------------------------------
# check.sbatch
# Purpose: After merging results_v2 into results: rebuild the cohort tables
#          with CaMi aggregate_counts.py and compare them with
#          results/09_tables.
# Inputs:  $COCKLE_ROOT/results; CaMi bin/aggregate_counts.py.
# Outputs: Rebuilt tables in $SCRATCH_DIR/merge_check/t09; comparison on
#          stdout.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/results_merge_20261013/check.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
#SBATCH --job-name=merge_check
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/merge_check/check_%j.out
set -euo pipefail
# Paths: from read-level/config/paths.env (source it before running; sbatch
# passes the environment on). The defaults are the original locations.
COCKLE_ROOT="${COCKLE_ROOT:-/scratch/ahakimzadeh/Alicia_nature_data}"
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
D=${COCKLE_ROOT}
PY=${CONDA_BASE}/envs/${CONDA_ENV}/bin/python
cd "$D"
"$PY" "${CAMI_DIR:-${COCKLE_ROOT}/cockle-microbiome}/bin/aggregate_counts.py" --project "$D" --results "$D/results" --outdir ${SCRATCH_DIR}/merge_check/t09
"$PY" "${READ_LEVEL_DIR:?source read-level/config/paths.env}/01_data_preparation/results_merge_20261013/compare.py" "$D/results/09_tables" ${SCRATCH_DIR}/merge_check/t09
