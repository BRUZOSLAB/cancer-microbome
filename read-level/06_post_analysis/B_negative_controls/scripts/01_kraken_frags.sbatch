#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 01_kraken_frags.sbatch
# Purpose: per-read Kraken2 standard-16 calls on the 2,000,000 pure-cockle
#          assembly fragments (calibration/false_positive_floor/frags.fa.gz).
#          The August run kept only reports (--output /dev/null);
#          pseudo-samples need the per-read calls. Same flags as
#          10_false_positive_floor.sbatch (single-end, memory-mapping),
#          confidence 0.05 (atlas) and 0.1 (robustness). (--output - suppresses
#          output in kraken2, so /dev/stdout is used.) Keeps classified reads
#          only (read id, taxid). Reports are compared with the August reports
#          afterwards.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && sbatch scripts/01_kraken_frags.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/01_kraken_frags.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 01_kraken_frags.sbatch — per-read Kraken2 standard-16 calls on the 2,000,000
# pure-cockle assembly fragments (calibration/false_positive_floor/frags.fa.gz).
# The August run kept only reports (--output /dev/null); pseudo-samples need the
# per-read calls. Same flags as 10_false_positive_floor.sbatch (single-end,
# --memory-mapping), confidence 0.05 (atlas) and 0.1 (robustness).
# (--output - suppresses output in kraken2, so /dev/stdout is used.)
# Keeps classified reads only (read id, taxid). Reports are compared with the
# August reports afterwards.
#SBATCH --job-name=B_k2frags
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/B_negative_controls
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/B_negative_controls/logs/k2frags_%j.out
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
A=${COCKLE_ROOT}
B=$A/analysis_20261016/B_negative_controls
O=$B/kraken_frags
DB=$A/kraken2_db/standard_16gb_20250402
IN=$A/calibration/false_positive_floor/frags.fa.gz
kraken2 --version | head -1
for c in 0.05 0.1; do
  kraken2 --db "$DB" --threads "$SLURM_CPUS_PER_TASK" --memory-mapping --confidence "$c" \
          --report "$O/frags.conf$c.report" --output /dev/stdout "$IN" 2> "$O/frags.conf$c.log" \
    | awk -F'\t' 'BEGIN{OFS="\t"} $1=="C"{print $2,$3}' | gzip -c > "$O/frags.conf$c.classified.tsv.gz"
  echo "[$(date '+%F %T')] conf $c done"
done
for c in 0.05 0.1; do
  if cmp -s "$O/frags.conf$c.report" "$A/calibration/false_positive_floor/std16_conf$c.report"; then
    echo "conf $c: report identical to the August report"
  else
    echo "conf $c: report DIFFERS from the August report"
  fi
done
