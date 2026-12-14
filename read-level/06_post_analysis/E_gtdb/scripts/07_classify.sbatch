#!/bin/bash
# ------------------------------------------------------------------------------
# 07_classify.sbatch
# Purpose: T8(c) GTDB R226 Kraken2 classification of the refined reads (the
#          std16 input), one DB load per task via --memory-mapping (hash stays
#          in page cache between samples). Confidence 0.05 = the atlas setting.
#          Per-read output keeps classified pairs only. Task 0 also runs the
#          negative control (2 M pure-cockle fragments). Sample list:
#          lists/batch_<TASK>.txt (written by 07_make_batches.py).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && sbatch scripts/07_classify.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/07_classify.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# T8(c) GTDB R226 Kraken2 classification of the refined reads (the std16 input), one
# DB load per task via --memory-mapping (hash stays in page cache between samples).
# Confidence 0.05 = the atlas setting. Per-read output keeps classified pairs only.
# Task 0 also runs the negative control (2 M pure-cockle fragments).
# Sample list: lists/batch_<TASK>.txt (written by 07_make_batches.py).
#SBATCH --job-name=t8_k2gtdb
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=16
#SBATCH --mem=780G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/E_gtdb/logs/k2/%x_%A_%a.out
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
export PATH=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin:$PATH
A=${COCKLE_ROOT}
E=$A/analysis_20261016/E_gtdb
DB=$E/db/k2_gtdb_r226_20250609
O=$E/rescue/k2gtdb; mkdir -p $O
T=${SLURM_ARRAY_TASK_ID:-0}
K="kraken2 --db $DB --memory-mapping --threads $SLURM_CPUS_PER_TASK --confidence 0.05"
if [[ $T == 0 && ! -f $O/negctl_frags.done ]]; then
  $K --report $O/negctl_frags.report --output /dev/stdout $A/calibration/false_positive_floor/frags.fa.gz 2> $O/negctl_frags.log \
    | awk -F'\t' '$1=="C"{print $2"\t"$3}' | gzip -c > $O/negctl_frags.C.tsv.gz
  touch $O/negctl_frags.done
fi
if [[ $T == 0 && ! -f $O/negctl_escaped.done ]]; then   # 2.2 M real escaped cockle pairs (verification_v2/noise)
  $K --paired --gzip-compressed --report $O/negctl_escaped.report --output /dev/stdout \
     $A/verification_v2/noise/escaped_1.fq.gz $A/verification_v2/noise/escaped_2.fq.gz 2> $O/negctl_escaped.log \
    | awk -F'\t' '$1=="C"{print $2"\t"$3}' | gzip -c > $O/negctl_escaped.C.tsv.gz
  touch $O/negctl_escaped.done
fi
while read -r S; do
  [[ -z $S || -f $O/$S.done ]] && continue
  t0=$(date +%s)
  $K --paired --gzip-compressed --report $O/$S.report --output /dev/stdout \
     $A/results/04_refined/$S.refined_1.fastq.gz $A/results/04_refined/$S.refined_2.fastq.gz 2> $O/$S.log \
    | awk -F'\t' '$1=="C"{print $2"\t"$3}' | gzip -c > $O/$S.C.tsv.gz
  echo "[$(date '+%F %T')] $S $(( $(date +%s) - t0 ))s"
  touch $O/$S.done
done < $E/rescue/lists/batch_$T.txt
