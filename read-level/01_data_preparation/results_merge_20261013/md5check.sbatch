#!/bin/bash
# ------------------------------------------------------------------------------
# md5check.sbatch
# Purpose: Verify every node checksum (provenance/MD5SUMS.slurm-10[2-5]) at its
#          path after the merge.
# Inputs:  $COCKLE_ROOT/results/provenance/MD5SUMS.*.
# Outputs: $SCRATCH_DIR/merge_check/md5_failures.txt; failure count on stdout.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/results_merge_20261013/md5check.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
#SBATCH --job-name=merge_md5
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/ahakimzadeh/merge_check/md5_%j.out
set -uo pipefail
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
R=${COCKLE_ROOT}/results
cd "$R"
# node checksum paths (relative to the old results_v2) -> new paths in results/
cat provenance/MD5SUMS.slurm-10[2-5] | sed -E \
  -e 's#  \./conf_#  provenance/kraken2_confidence_sweep/conf_#' \
  -e 's#  \./confidence_choice/#  provenance/confidence_choice/#' \
  -e 's#  \./#  #' > ${SCRATCH_DIR}/merge_check/expected.md5
wc -l < ${SCRATCH_DIR}/merge_check/expected.md5
split -n l/16 -d ${SCRATCH_DIR}/merge_check/expected.md5 ${SCRATCH_DIR}/merge_check/part_
ls ${SCRATCH_DIR}/merge_check/part_* | xargs -P 16 -I{} sh -c 'md5sum -c --quiet "{}" > "{}.res" 2>&1; echo $? >> "{}.res"'
cat ${SCRATCH_DIR}/merge_check/part_*.res | grep -v -E '^[0-9]+$' | sort > ${SCRATCH_DIR}/merge_check/md5_failures.txt
echo "failures: $(wc -l < ${SCRATCH_DIR}/merge_check/md5_failures.txt)"
head -50 ${SCRATCH_DIR}/merge_check/md5_failures.txt
