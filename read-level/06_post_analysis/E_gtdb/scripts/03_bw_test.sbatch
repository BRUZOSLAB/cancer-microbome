#!/bin/bash
# ------------------------------------------------------------------------------
# 03_bw_test.sbatch
# Purpose: 4 parallel ranges of 1 GiB
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && sbatch scripts/03_bw_test.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/03_bw_test.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=t8_bwtest
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/E_gtdb/logs/%x_%j.out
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
U=https://genome-idx.s3.amazonaws.com/kraken/gtdb_genome_reps_20250609/hash.k2d
curl -sS -r 0-4294967295 -o /dev/null -w 'single stream: %{size_download} bytes in %{time_total}s = %{speed_download} B/s\n' $U
# 4 parallel ranges of 1 GiB
t0=$(date +%s.%N)
for i in 0 1 2 3; do s=$((i*1073741824)); e=$((s+1073741823)); curl -sS -r $s-$e -o /dev/null $U & done; wait
t1=$(date +%s.%N); echo "4 streams x 1GiB: $(echo "4*1073741824/($t1-$t0)" | bc) B/s"
