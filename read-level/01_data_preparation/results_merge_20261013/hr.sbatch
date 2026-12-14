#!/bin/bash
# ------------------------------------------------------------------------------
# hr.sbatch
# Purpose: Rebuild the human-removal tables with the repointed
#          01_build_tables.py and compare them with the archived tables.
# Inputs:  $SCRATCH_DIR/merge_check/hr/01_build_tables_check.py: a copy of
#          human_removal_vs_contaminants/01_build_tables.py
#          (05_early_qc_and_reports) with its output set to the local tables/
#          folder.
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
PY=${CONDA_BASE}/envs/${CONDA_ENV}/bin/python
cd ${SCRATCH_DIR}/merge_check/hr
"$PY" 01_build_tables_check.py > build.log 2>&1 || { tail build.log; exit 1; }
for f in contaminant_genus_list.tsv bracken_genus_bacteria_v2.tsv per_sample_human_removal_and_contaminants.tsv; do
  cmp -s tables/$f ${COCKLE_ROOT}/human_removal_vs_contaminants/tables/$f && echo "same $f" || echo "DIFF $f"
done
