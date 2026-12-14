#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_build_panel.sbatch
# Purpose: contamination screen of panel sequences: Kraken2 standard-16 on 5-kb
#          windows of every panel contig
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && sbatch scripts/02_build_panel.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/02_build_panel.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --job-name=F_panel
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/F_parasite_viral/logs/%x_%j.log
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
ROOT=${COCKLE_ROOT}
B=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
cd $F/refs
$B/python -I $F/scripts/02_build_panel.py
$B/seqkit stats -a panel.fa > panel.stats.tsv
$B/samtools faidx panel.fa
$B/minimap2 -x sr -d panel.mmi panel.fa
# contamination screen of panel sequences: Kraken2 standard-16 on 5-kb windows of every panel contig
$B/seqkit sliding -s 5000 -W 5000 -g panel.fa > panel_windows.fa
$B/kraken2 --db $ROOT/kraken2_db/standard_16gb_20250402 --threads ${SLURM_CPUS_PER_TASK:-2} --confidence 0.1 \
  --output panel_windows.kraken2.out --report panel_windows.kraken2.report panel_windows.fa
# pure-cockle negative control (2,000,000 fragments of the cockle assembly)
$B/minimap2 -t ${SLURM_CPUS_PER_TASK:-2} -x sr -a --sam-hit-only -N 5 panel.mmi $ROOT/calibration/false_positive_floor/frags.fa.gz \
  | $B/samtools view -b -o $F/refs/purecockle_vs_panel.bam -
echo OK
