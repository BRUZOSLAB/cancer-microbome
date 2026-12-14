#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_derive_flowcells.sbatch
# Purpose: Recover flowcell and lane for every sample from the read headers
#          (first 200,000 reads).
# Inputs:  $COCKLE_ROOT/fastq/*_1.fastq.gz, fastq_from_bam/*_1.fastq.gz,
#          manifests/sample_name_map.csv, manifests/skipped_bam_only.tsv.
# Outputs: $COCKLE_ROOT/manifests/flowcell_map.tsv (copy in manifests/).
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/02_derive_flowcells.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
# Recover flowcell/lane per sample from read headers (see bin/derive_flowcells.sh).
# Runs on slurm-406 because that is where /scratch is local — scanning 563 FASTQ
# heads across NFS from the login node would pull ~100 GB over the wire and
# compete with the live PROFILE run for I/O.
# Deliberately modest (--jobs 6): the PROFILE run owns this node.
#SBATCH --job-name=flowcells
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/cockle-microbiome
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/flowcells_%j.out
#SBATCH --error=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/flowcells_%j.out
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
DATA="${COCKLE_ROOT}"
eval "$(${CONDA_BASE}/bin/conda shell.bash hook)"
conda activate "${CONDA_ENV}"
OUT="$DATA/manifests/flowcell_map.tsv"
echo "sample_code	source	flowcell	lane	reads	frac_of_sampled" > "$OUT"
DATA="$DATA" bash "${READ_LEVEL_DIR:?source read-level/config/paths.env}/01_data_preparation/derive_flowcells.sh" \
    --nreads 200000 --jobs 6 --data "$DATA" >> "$OUT"
echo "wrote $OUT"
wc -l "$OUT"
cut -f1 "$OUT" | tail -n +2 | sort -u | wc -l | xargs echo "distinct samples:"
cut -f3 "$OUT" | tail -n +2 | sort -u | wc -l | xargs echo "distinct flowcells:"
