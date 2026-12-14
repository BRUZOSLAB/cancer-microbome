#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 06_pileup_check.sh
# Purpose: Share of each sample's Kraken 2 Vibrio reads that fall on three
#          short Vibrionaceae contigs where WGA hemolymph Vibrio reads piled
#          up.
# Inputs:  Sample codes (arguments); verification_v2 readcheck outputs;
#          panel/vibrio_pileup_contigs.fa.
# Outputs: TSV on stdout (saved as tables/vibrio_pileup_check.tsv).
# Run:     source read-level/config/paths.env && bash <deployed>/06_pileup_check.sh <samples> > vibrio_pileup_check.tsv
# ------------------------------------------------------------------------------
# Share of each sample's Kraken2 Vibrio reads that fall on the three short Vibrionaceae
# contigs where WGA tumour-haemolymph Vibrio reads piled up (panel/vibrio_pileup_contigs.fa).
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
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
A=${COCKLE_ROOT}; V=$A/verification_v2
echo -e "sample\ttissue\tdna_prep\tvibrio_clade_pairs\tpairs_on_pileup_contigs"
for S in "$@"; do
  n=$(minimap2 -ax sr -t 8 "$V/panel/vibrio_pileup_contigs.fa" "$A/results/04_refined/$S.refined_1.fastq.gz" "$A/results/04_refined/$S.refined_2.fastq.gz" 2>/dev/null \
      | samtools view -F 0x904 - | awk -F'\t' '{print $1}' | sort -u | wc -l)
  v=$(awk -F'\t' '$5=="662"{print $2}' "$A/results/05_kraken2/$S.kraken2.report")
  m=$(awk -F'\t' -v s="$S" '$2==s{print $7"\t"$4}' "$A/results/09_tables/sample_metadata.tsv" 2>/dev/null)
  echo -e "$S\t$m\t${v:-0}\t$n"
done
