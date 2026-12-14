#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# m0_sketch.sbatch
# Purpose: skani sketch of the GTDB r226 species representatives of the
#          families/order that hold the target genera (Micrococcaceae,
#          Enterobacteriaceae, Xanthomonadaceae, order Pseudomonadales incl.
#          Moraxellaceae and Endozoicomonadaceae): 6,072 genomes listed in
#          mags/gtdb_subset_paths.txt (from bac120_taxonomy_r226_reps.tsv). No
#          prebuilt sketch exists in
#          /slurm-databases/GTDB_tk/r226/release226/skani (only genome FASTAs).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch scripts/m0_sketch.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m0_sketch.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# m0_sketch.sbatch - skani sketch of the GTDB r226 species representatives of the families/order
# that hold the target genera (Micrococcaceae, Enterobacteriaceae, Xanthomonadaceae, order
# Pseudomonadales incl. Moraxellaceae and Endozoicomonadaceae): 6,072 genomes listed in
# mags/gtdb_subset_paths.txt (from bac120_taxonomy_r226_reps.tsv). No prebuilt sketch exists
# in /slurm-databases/GTDB_tk/r226/release226/skani (only genome FASTAs).
#SBATCH --job-name=c_sketch
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/m0_sketch_%j.log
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
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
M=${COCKLE_ROOT}/analysis_20261016/C_contam_misassign/mags
rm -rf "$M/gtdb_sketch"
skani sketch -l "$M/gtdb_subset_paths.txt" -o "$M/gtdb_sketch" -t 4
ls "$M/gtdb_sketch" | wc -l
