#!/bin/bash
# ------------------------------------------------------------------------------
# 01_map.sbatch
# Purpose: J_skin_species: which Cutibacterium / Staphylococcus species are in
#          healthy foot? 25 healthy native foot libraries (most Cutibacterium
#          or Staphylococcus reads, batch flowcells excluded) mapped to 111
#          GTDB R226 species representatives (all Cutibacterium,
#          Staphylococcus, Mammaliicoccus, Propionibacterium,
#          Acidipropionibacterium).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/J_skin_species" && sbatch scripts/01_map.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/J_skin_species/scripts/01_map.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# J_skin_species: which Cutibacterium / Staphylococcus species are in healthy foot? 25 healthy native foot libraries
# (most Cutibacterium or Staphylococcus reads, batch flowcells excluded) mapped to 111 GTDB R226 species representatives
# (all Cutibacterium, Staphylococcus, Mammaliicoccus, Propionibacterium, Acidipropionibacterium).
#SBATCH --job-name=skin_map
#SBATCH --partition=slurm
#SBATCH -w slurm-104
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=128
#SBATCH --mem=200G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/J_skin_species/logs/%x_%j.out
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
export PATH=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin:$PATH
W=${SCRATCH_DIR}/J_skin_species; T=$SLURM_CPUS_PER_TASK; cd $W
mkdir -p ref/g
tail -n +2 ref/genomes.tsv | cut -f1,4 | xargs -P 64 -L 1 sh -c \
  'zcat "$1" | awk -v a="$0" '"'"'/^>/{print ">"a"|"substr($1,2); next}{print}'"'"' > ref/g/$0.fa'
cat ref/g/*.fa > ref/panel.fa; rm -rf ref/g; samtools faidx ref/panel.fa
minimap2 -x sr -t $T -d ref/panel.mmi ref/panel.fa
while read -r S; do
  minimap2 -ax sr -t $T --secondary=no ref/panel.mmi reads/$S.refined_1.fastq.gz reads/$S.refined_2.fastq.gz 2> out/$S.mm2.log \
    | samtools view -u -F 0x904 -q 10 - | samtools sort -@ 16 -m 2G -o out/$S.bam -
  samtools index out/$S.bam; echo "[$(date '+%F %T')] $S $(samtools view -c out/$S.bam)"
done < ref/samples.txt
python $W/02_species.py $W
echo ALL_DONE
