#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# strain_check3.sbatch
# Purpose: Adds the references in refs3.txt to the panel, remaps the reads and
#          runs strain_check3.py.
# Inputs:  those of strain_check3.py
# Outputs: those of strain_check3.py
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && sbatch strain_test/strain_check3.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_check3.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --job-name=h_strain3
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-106
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/strain_test/strain_check3_%j.log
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
READS=${COCKLE_ROOT}/results/04_refined
GT=${DB_DIR}/GTDB_tk/r226/release226/skani/database
mkdir -p bam3 merged3
cp refs2.fa refs3.fa
while IFS=$'\t' read -r acc name; do
  dbp=${acc#*_}; dbp=${dbp%%_*}; dig=${acc##*_}; dig=${dig%%.*}; ver=${acc##*.}
  tag=$(echo "$name" | awk '{print "ctl_"tolower(substr($1,1,4))"_"$2}')
  zcat "$GT/$dbp/${dig:0:3}/${dig:3:3}/${dig:6:3}/${dbp}_${dig}.${ver}_genomic.fna.gz" | sed "s/^>\([^ ]*\).*/>$tag|\1/" >> refs3.fa
done < refs3.txt
samtools faidx refs3.fa
cut -f1 refs3.fa.fai | cut -d'|' -f1 | sort | uniq -c
minimap2 -x sr -d refs3.mmi refs3.fa
map_one() {
  c=$1
  minimap2 -t 2 -ax sr --secondary=no refs3.mmi "$READS/$c.refined_1.fastq.gz" "$READS/$c.refined_2.fastq.gz" 2>/dev/null \
    | samtools view -u -F 2308 -q 30 -e '[NM]/rlen<=0.03' - \
    | samtools sort -@1 -o "bam3/$c.bam" -
}
export -f map_one
export READS
tail -n +2 samples.tsv | cut -f1 | sort -u | xargs -P 30 -I{} bash -c 'map_one {}'
python strain_check3.py
