#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 04_map.sbatch
# Purpose: Array task i maps samples (i*CHUNK .. i*CHUNK+CHUNK-1) of
#          samples.txt to the panel.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && sbatch scripts/04_map.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/04_map.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --job-name=F_map
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/F_parasite_viral/logs/map_%A_%a.log
# Array task i maps samples (i*CHUNK .. i*CHUNK+CHUNK-1) of samples.txt to the panel.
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
export ROOT=${COCKLE_ROOT} F=${COCKLE_ROOT}/analysis_20261016/F_parasite_viral
F=${COCKLE_ROOT}/analysis_20261016/F_parasite_viral
D=${COCKLE_ROOT}/results/04_dedup
B=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
CHUNK=${CHUNK:-10}
mkdir -p $F/maps
start=$(( SLURM_ARRAY_TASK_ID * CHUNK + 1 ))
end=$(( start + CHUNK - 1 ))
sed -n "${start},${end}p" $F/samples.txt | while read s; do
  [ -s $F/maps/$s.done ] && continue
  t0=$(date +%s)
  $B/minimap2 -t ${SLURM_CPUS_PER_TASK:-2} -x sr -a --sam-hit-only -N 5 $F/refs/panel.mmi $D/$s.nonhost_1.fastq.gz $D/$s.nonhost_2.fastq.gz 2> $F/maps/$s.mm2.log \
    | $B/python -I $F/scripts/03_samfilter.py $F/maps/$s.mates.tsv.gz.tmp
  mv $F/maps/$s.mates.tsv.gz.tmp $F/maps/$s.mates.tsv.gz
  echo -e "$s\t$(( $(date +%s) - t0 ))s\t$(date +%FT%T)\t$(hostname)" > $F/maps/$s.done
done
