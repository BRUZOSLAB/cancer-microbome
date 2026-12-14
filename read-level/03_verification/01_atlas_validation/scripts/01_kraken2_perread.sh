#!/bin/bash
# ------------------------------------------------------------------------------
# 01_kraken2_perread.sh
# Purpose: Re-classify selected samples with per-read output (confidence 0 and
#          0.1), with the pipeline's database and flags.
# Inputs:  Sample codes as arguments; results/04_dedup reads; Kraken 2
#          standard-16.
# Outputs:
#          $COCKLE_ROOT/atlas_validation/kraken2/<sample>.conf{0,0.1}.{report,out.gz,log}.
# Run:     source read-level/config/paths.env && bash <deployed>/01_kraken2_perread.sh DNCE17_3646F EICE18_872F ECCE18_75M
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/atlas_validation/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# Re-classify selected samples with per-read output, same DB/flags as pipeline (modules/local/kraken2_bracken.nf)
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
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/mnt/slurm-406/ahakimzadeh/Alicia_nature_data}")"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
A=${COCKLE_ROOT}
V=$A/atlas_validation
B=${CONDA_BASE}/envs/${CONDA_ENV}/bin
DB=$A/kraken2_db/standard_16gb_20250402
for s in "$@"; do
  for c in 0 0.1; do
    $B/kraken2 --db $DB --threads 16 --paired --memory-mapping --confidence $c \
      --report $V/kraken2/$s.conf$c.report --output >(gzip > $V/kraken2/$s.conf$c.out.gz) \
      $A/results/04_dedup/$s.nonhost_1.fastq.gz $A/results/04_dedup/$s.nonhost_2.fastq.gz \
      2> $V/kraken2/$s.conf$c.log
  done
done
