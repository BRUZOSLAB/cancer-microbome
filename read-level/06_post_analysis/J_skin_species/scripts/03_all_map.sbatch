#!/bin/bash
# ------------------------------------------------------------------------------
# 03_all_map.sbatch
# Purpose: J_skin_species, all samples: every healthy foot sample where the
#          atlas detects Cutibacterium (216) or Staphylococcus (78), 224 in
#          all, mapped to the same 111 GTDB R226 genomes as the 25-sample test.
#          Thresholds fixed before the run (03_verdicts.py).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/J_skin_species" && sbatch scripts/03_all_map.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/J_skin_species/scripts/03_all_map.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# J_skin_species, all samples: every healthy foot sample where the atlas detects Cutibacterium (216) or Staphylococcus (78),
# 224 in all, mapped to the same 111 GTDB R226 genomes as the 25-sample test. Thresholds fixed before the run (03_verdicts.py).
#SBATCH --job-name=skin_all
#SBATCH --partition=slurm
#SBATCH -w slurm-104
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=128
#SBATCH --mem=300G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/J_skin_all/logs/%x_%j.out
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
W=${SCRATCH_DIR}/J_skin_all; cd $W
mkdir -p ref/g
tail -n +2 ref/genomes.tsv | cut -f1,4 | xargs -P 64 -L 1 sh -c \
  'zcat "$1" | awk -v a="$0" '"'"'/^>/{print ">"a"|"substr($1,2); next}{print}'"'"' > ref/g/$0.fa'
cat ref/g/*.fa > ref/panel.fa; rm -rf ref/g; samtools faidx ref/panel.fa
minimap2 -x sr -t 32 -d ref/panel.mmi ref/panel.fa
export W
map1() { S=$1
  minimap2 -ax sr -t 8 --secondary=no $W/ref/panel.mmi $W/reads/$S.refined_1.fastq.gz $W/reads/$S.refined_2.fastq.gz 2> $W/out/$S.mm2.log \
    | samtools view -u -F 0x904 -q 10 - | samtools sort -@ 2 -m 1G -o $W/out/$S.bam - 2>/dev/null
  samtools index $W/out/$S.bam; samtools coverage -H $W/out/$S.bam > $W/out/$S.cov; echo "$S done"; }
export -f map1
xargs -P 16 -I{} bash -c 'map1 {}' < ref/samples.txt
python $W/03_verdicts.py $W
echo ALL_DONE
