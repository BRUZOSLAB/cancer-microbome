#!/bin/bash
# ------------------------------------------------------------------------------
# run_estimate.sh
# Purpose: usage: run_estimate.sh <set> <samples.tsv> <regions.tsv>
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && bash scripts/run_estimate.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/run_estimate.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/D_tumour_burden
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=01:00:00
#SBATCH -o /scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/D_tumour_burden/logs/est_%j.log
# usage: run_estimate.sh <set> <samples.tsv> <regions.tsv>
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
P=${COCKLE_ROOT}/analysis_20261016/D_tumour_burden
sed "s#/mnt/slurm-406/#/scratch/#g" $P/scripts/03_estimate.py > $P/work/tmp_03_estimate.py
${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin/python -I $P/work/tmp_03_estimate.py "$@"
