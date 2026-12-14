#!/bin/bash
# ------------------------------------------------------------------------------
# delete.sbatch
# Purpose: Delete run-1 read files that the refined results superseded, after
#          listing every path and size.
# Inputs:  $COCKLE_ROOT/results/01_trimmed, 02_host_removed, 03_human_removed,
#          _to_delete_run1_superseded.
# Outputs: logs/results_merge_20261013/deleted_files.tsv; the files are
#          deleted.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/results_merge_20261013/delete.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Destructive. Kept as the record of what was removed; run only after the checks above pass.
# ------------------------------------------------------------------------------
#SBATCH --job-name=merge_delete
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/results
#SBATCH --output=/scratch/ahakimzadeh/merge_check/delete_%j.out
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
cd ${COCKLE_ROOT}/results
L=${COCKLE_ROOT}/logs/results_merge_20261013/deleted_files.tsv
printf 'path\tbytes\n' > "$L"
find 01_trimmed -maxdepth 1 -type f -name '*.trim_[12].fastq.gz' -printf 'results/%p\t%s\n' >> "$L"
find 02_host_removed -maxdepth 1 -type f -name '*.nohost_[12].fastq.gz' -printf 'results/%p\t%s\n' >> "$L"
find 03_human_removed -maxdepth 1 -type f -name '*.nonhost_predup_[12].fastq.gz' -printf 'results/%p\t%s\n' >> "$L"
find _to_delete_run1_superseded -type f -printf 'results/%p\t%s\n' >> "$L"
echo "listed: $(($(wc -l < "$L") - 1)) files"
df -h /scratch | tail -1
find 01_trimmed -maxdepth 1 -type f -name '*.trim_[12].fastq.gz' -delete
find 02_host_removed -maxdepth 1 -type f -name '*.nohost_[12].fastq.gz' -delete
find 03_human_removed -maxdepth 1 -type f -name '*.nonhost_predup_[12].fastq.gz' -delete
rm -r ${COCKLE_ROOT}/results/_to_delete_run1_superseded
echo "after: 01=$(ls 01_trimmed | wc -l) 02=$(ls 02_host_removed | wc -l) 03=$(ls 03_human_removed | wc -l) 04_dedup=$(ls 04_dedup | wc -l)"
df -h /scratch | tail -1
