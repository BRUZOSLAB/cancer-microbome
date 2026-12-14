#!/bin/bash
# ------------------------------------------------------------------------------
# hr.sbatch
# Purpose: Rebuild the human-removal tables with the repointed
#          01_build_tables.py and compare them with the archived tables.
# Inputs:  A copy of
#          05_early_qc_and_reports/human_removal_vs_contaminants/01_build_tables.py
#          in $SCRATCH_DIR/merge_check/hr.
# Outputs: same/DIFF per table on stdout.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/results_merge_20261013/hr.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
#SBATCH --job-name=merge_hr
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/ahakimzadeh/merge_check/hr_%j.out
set -euo pipefail
# Paths: from read-level/config/paths.env (source it before running; sbatch
# passes the environment on). The defaults are the original locations.
COCKLE_ROOT="${COCKLE_ROOT:-/scratch/ahakimzadeh/Alicia_nature_data}"
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
PY=${CONDA_BASE}/envs/${CONDA_ENV}/bin/python
cd ${SCRATCH_DIR}/merge_check/hr
"$PY" 01_build_tables_check.py > build.log 2>&1 || { tail build.log; exit 1; }
for f in contaminant_genus_list.tsv bracken_genus_bacteria_v2.tsv per_sample_human_removal_and_contaminants.tsv; do
  cmp -s tables/$f ${COCKLE_ROOT}/human_removal_vs_contaminants/tables/$f && echo "same $f" || echo "DIFF $f"
done
