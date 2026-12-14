#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# strain_test.sbatch
# Purpose: Builds the reference set (two GTDB r226 genomes and the
#          Renibacterium bin from C_contam_misassign), maps the refined reads
#          of the samples in samples.tsv competitively to it (minimap2), and
#          runs strain_compare.py.
# Inputs:  those of strain_compare.py
# Outputs: those of strain_compare.py
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && sbatch strain_test/strain_test.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_test.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=h_strain
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-106
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test/strain_test_%j.log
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
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
ROOT=${COCKLE_ROOT}
READS=$ROOT/results/04_refined
GT=${DB_DIR}/GTDB_tk/r226/release226/skani/database
mkdir -p bam merged
{ zcat $GT/GCA/901/472/455/GCA_901472455.1_genomic.fna.gz | sed 's/^>\([^ ]*\).*/>lecl|\1/'
  zcat $GT/GCF/030/128/875/GCF_030128875.1_genomic.fna.gz | sed 's/^>\([^ ]*\).*/>steno|\1/'
  sed 's/^>\([^ ]*\).*/>reni|\1/' $ROOT/analysis_20261016/C_contam_misassign/mags/stress_test/unbiased_cluster_0.fa
} > refs.fa
samtools faidx refs.fa
minimap2 -x sr -d refs.mmi refs.fa
map_one() {
  c=$1
  minimap2 -t 2 -ax sr --secondary=no refs.mmi "$READS/$c.refined_1.fastq.gz" "$READS/$c.refined_2.fastq.gz" 2>/dev/null \
    | samtools view -u -F 2308 -q 30 -e '[NM]/rlen<=0.03' - \
    | samtools sort -@1 -o "bam/$c.bam" -
  samtools index "bam/$c.bam"
}
export -f map_one
export READS
tail -n +2 samples.tsv | cut -f1 | sort -u | xargs -P 30 -I{} bash -c 'map_one {}'
python strain_compare.py
