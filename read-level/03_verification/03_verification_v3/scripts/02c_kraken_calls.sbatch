#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02c_kraken_calls.sbatch
# Purpose: Full Kraken 2 per-read calls for samples without Kaiju-only units
#          (input of 01c_kaiju_extra.py).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/02c_kraken_calls.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 02c_kraken_calls.sbatch — full Kraken2 per-read calls for samples without
# Kaiju-only units (02k_kaiju_draw.sbatch already keeps them for the others).
# Needed by 01c_kaiju_extra.py (read-level merge). Same rerun and byte-identical
# report gate as 02_kraken.sbatch. Output: kaiju_draw/<S>.{k2calls.tsv.gz,report_check}
# USE: sbatch -w slurm-406 --array=1-N --export=ALL,LIST=<file> 02c_kraken_calls.sbatch
# =============================================================================
#SBATCH --job-name=v3_k2calls
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/verification_v3/logs/k2calls_%A_%a.out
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
A=${A_ROOT:-${COCKLE_ROOT}}
V=$A/verification_v3; K=$V/kaiju_draw; DB=$A/kraken2_db/standard_16gb_20250402
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${LIST:?}")
W=$V/tmp/k2c_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
kraken2 --db "$DB" --memory-mapping --threads "${SLURM_CPUS_PER_TASK:-4}" --confidence 0.05 --paired --gzip-compressed \
        --report "$W/r" --output "$W/out.k2" \
        "$A/results/04_refined/$S.refined_1.fastq.gz" "$A/results/04_refined/$S.refined_2.fastq.gz" 2> "$W/log"
cmp -s "$W/r" "$A/results/05_kraken2/$S.kraken2.report" || { echo MISMATCH > "$K/$S.report_check"; exit 1; }
awk -F'\t' '$1=="C"{print $2"\t"$3}' "$W/out.k2" | gzip -c > "$W/$S.k2calls.tsv.gz"
mv "$W/$S.k2calls.tsv.gz" "$K/"; echo match > "$K/$S.report_check"
echo "[$(date '+%F %T')] DONE $S"
