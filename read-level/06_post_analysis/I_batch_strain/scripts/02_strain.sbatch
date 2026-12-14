#!/bin/bash
# ------------------------------------------------------------------------------
# 02_strain.sbatch
# Purpose: I_batch_strain step 2: genome assignment and lane-strain test
#          (02_strain.py). Runs after 01_map.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/I_batch_strain" && sbatch scripts/02_strain.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/I_batch_strain/scripts/02_strain.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# I_batch_strain step 2: genome assignment and lane-strain test (02_strain.py). Runs after 01_map.
#SBATCH --job-name=bs_strain
#SBATCH --partition=slurm
#SBATCH -w slurm-104
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/ahakimzadeh/I_batch_strain/logs/%x_%j.out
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
export PATH=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin:$PATH
W=${SCRATCH_DIR}/I_batch_strain
grep -q ALL_DONE $W/logs/bs_map_*.out
python $W/02_strain.py $W
