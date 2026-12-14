#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 11_hostmask.sbatch
# Purpose: Host-shared region mask: tile every non-decoy panel sequence into
#          150-bp fragments (step 50) and align them to the cockle host
#          reference used for host removal (host_v2, 3 assemblies). Panel
#          positions whose fragments align to host (>=90% identity over >=50%
#          of the fragment) are masked in 05_aggregate.py, together with
#          positions hit by the 2,000,000 pure-cockle fragments.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && sbatch scripts/11_hostmask.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/11_hostmask.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --job-name=F_hostmask
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/F_parasite_viral/logs/%x_%j.log
# Host-shared region mask: tile every non-decoy panel sequence into 150-bp fragments (step 50)
# and align them to the cockle host reference used for host removal (host_v2, 3 assemblies).
# Panel positions whose fragments align to host (>=90% identity over >=50% of the fragment)
# are masked in 05_aggregate.py, together with positions hit by the 2,000,000 pure-cockle fragments.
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
B=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
cd $F/refs
$B/seqkit grep -r -v -p "^decoy_host__" panel.fa | $B/seqkit sliding -s 50 -W 150 > panel_tiles.fa
$B/minimap2 -t ${SLURM_CPUS_PER_TASK} -x sr -a --sam-hit-only -N 5 $ROOT/reference/host_v2/host_v2.sr.mmi panel_tiles.fa \
  | $B/samtools view -F 4 - | awk -F'\t' '{print $1"\t"$6"\t"$12}' | gzip > panel_tiles_vs_host.tsv.gz
rm -f panel_tiles.fa
echo OK
