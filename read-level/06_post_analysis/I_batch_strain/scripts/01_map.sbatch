#!/bin/bash
# ------------------------------------------------------------------------------
# 01_map.sbatch
# Purpose: I_batch_strain step 1: map refined reads of 54 samples (27
#          batch-lane, 23 non-batch with the most Brevundimonas/Agrobacterium
#          reads, 4 non-batch with none) to 614 GTDB R226 species
#          representatives (Brevundimonas, Agrobacterium, Rhizobium, Brucella,
#          Methylobacterium). Keeps mapped primary reads only. Runs on
#          slurm-104 (node used in the original run); inputs staged from the
#          login node, md5-verified.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/I_batch_strain" && sbatch scripts/01_map.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/I_batch_strain/scripts/01_map.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# I_batch_strain step 1: map refined reads of 54 samples (27 batch-lane, 23 non-batch with the most
# Brevundimonas/Agrobacterium reads, 4 non-batch with none) to 614 GTDB R226 species representatives
# (Brevundimonas, Agrobacterium, Rhizobium, Brucella, Methylobacterium). Keeps mapped primary reads only.
# Runs on slurm-104 (node used in the original run); inputs staged from the login node, md5-verified.
#SBATCH --job-name=bs_map
#SBATCH --partition=slurm
#SBATCH -w slurm-104
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=128
#SBATCH --mem=400G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/I_batch_strain/logs/%x_%j.out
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
W=${SCRATCH_DIR}/I_batch_strain
T=$SLURM_CPUS_PER_TASK
cd $W
if [[ ! -f ref/panel.done ]]; then
  mkdir -p ref/g
  tail -n +2 ref/genomes.tsv | cut -f1,4 | xargs -P 64 -L 1 sh -c \
    'zcat "$1" | awk -v a="$0" '"'"'/^>/{print ">"a"|"substr($1,2); next}{print}'"'"' > ref/g/$0.fa'
  cat ref/g/*.fa > ref/panel.fa
  grep '^>' ref/panel.fa | sed 's/^>//' | awk -F'|' '{print $0"\t"$1}' > ref/contig2genome.tsv
  samtools faidx ref/panel.fa
  minimap2 -x sr -t $T -I 16G -d ref/panel.mmi ref/panel.fa
  rm -rf ref/g
  touch ref/panel.done
  echo "[$(date '+%F %T')] panel: $(grep -c . ref/contig2genome.tsv) contigs"
fi
mkdir -p out
while read -r S; do
  [[ -f out/$S.done ]] && continue
  t0=$(date +%s)
  minimap2 -ax sr -t $T --secondary=no ref/panel.mmi reads/$S.refined_1.fastq.gz reads/$S.refined_2.fastq.gz 2> out/$S.mm2.log \
    | samtools view -u -F 0x904 - | samtools sort -@ 16 -m 2G -o out/$S.bam -
  samtools index out/$S.bam
  echo "[$(date '+%F %T')] $S $(samtools view -c out/$S.bam) mapped reads, $(( $(date +%s) - t0 ))s"
  touch out/$S.done
done < ref/samples.txt
echo ALL_DONE
