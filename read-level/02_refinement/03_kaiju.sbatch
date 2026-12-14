#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 03_kaiju.sbatch
# Purpose: Kaiju (nr_euk) on the refined reads, loading the index once per
#          batch with kaiju-multi; phylum, species and domain tables per
#          sample.
# Inputs:  results/04_refined/<sample>.refined_{1,2}.fastq.gz; Kaiju nr_euk
#          index, nodes.dmp, names.dmp.
# Outputs: results/07_kaiju/<sample>.kaiju.{phylum,species,summary}.tsv.
# Run:     sbatch -w <node> --dependency=afterany:<refine job> --export=ALL,LIST=<sample list> read-level/02_refinement/03_kaiju.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
# =============================================================================
# 03_kaiju.sbatch — Kaiju on the refined reads, one index load per batch
# -----------------------------------------------------------------------------
# kaiju-multi loads the ~187 GB nr_euk index once and classifies a whole list of
# samples, instead of reloading it per sample. Tables are made exactly as in
# modules/local/kaiju.nf. Samples without complete refined reads are skipped
# and listed, so a failed refine task cannot silently vanish.
#
# USE: sbatch -w <node> --dependency=afterany:<refine job> \
#        --export=ALL,LIST=<sample list> 03_kaiju.sbatch
# =============================================================================
#SBATCH --job-name=cockle_kaiju_v2
#SBATCH --partition=slurm
#SBATCH --cpus-per-task=32
#SBATCH --mem=240G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/cockle_refine
#SBATCH --output=/scratch/ahakimzadeh/cockle_refine/logs/kaiju_%j.out
#SBATCH --error=/scratch/ahakimzadeh/cockle_refine/logs/kaiju_%j.out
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
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
P=${ROOT:-${SCRATCH_DIR}/cockle_refine}
R=$P/results/04_refined
O=$P/results/07_kaiju
NODES=${DB_DIR}/Kaiju/nodes.dmp
NAMES=${DB_DIR}/Kaiju/names.dmp
DB=${DB_DIR}/Kaiju/kaiju_db_nr_euk.fmi
T=${SLURM_CPUS_PER_TASK:-32}
: "${LIST:?LIST=sample list}"
mkdir -p "$O"; W=$P/tmp/kaiju_$SLURM_JOB_ID; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT

todo=(); skipped=()
while read -r s; do
  [[ -z "$s" ]] && continue
  [[ -s "$O/$s.kaiju.species.tsv" ]] && continue
  if [[ -s "$R/$s.refine.stats.tsv" && -s "$R/$s.refined_1.fastq.gz" ]]; then todo+=("$s"); else skipped+=("$s"); fi
done < "$LIST"
echo "[$(date '+%F %T')] $(hostname -s): ${#todo[@]} to run, ${#skipped[@]} skipped (no refined reads): ${skipped[*]:-none}"
[[ ${#todo[@]} -gt 0 ]] || exit 0

j() { local IFS=,; echo "$*"; }
i1=(); i2=(); out=()
for s in "${todo[@]}"; do i1+=("$R/$s.refined_1.fastq.gz"); i2+=("$R/$s.refined_2.fastq.gz"); out+=("$W/$s.kaiju.out"); done
kaiju-multi -t "$NODES" -f "$DB" -z "$T" -i "$(j "${i1[@]}")" -j "$(j "${i2[@]}")" -o "$(j "${out[@]}")" 2> "$W/kaiju-multi.log"
cp "$W/kaiju-multi.log" "$O/kaiju-multi_$SLURM_JOB_ID.log"

for s in "${todo[@]}"; do
  f=$W/$s.kaiju.out; [[ -s "$f" ]] || { echo "no kaiju output for $s" >&2; continue; }
  kaiju2table -t "$NODES" -n "$NAMES" -r phylum -l superkingdom,phylum -o "$W/$s.kaiju.phylum.tsv" "$f" 2> "$W/$s.kaiju.log" \
    || : > "$W/$s.kaiju.phylum.tsv"
  kaiju2table -t "$NODES" -n "$NAMES" -r species -o "$W/$s.kaiju.species.tsv" "$f" 2>> "$W/$s.kaiju.log" \
    || : > "$W/$s.kaiju.species.tsv"
  awk -F'\t' 'NR>1 && $NF!="" { split($NF, a, ";"); k=a[1]; gsub(/^ +| +$/, "", k); if (k != "") reads[k] += $3 }
      END { for (k in reads) printf "%s\t%d\n", k, reads[k] }' "$W/$s.kaiju.phylum.tsv" | sort -k2,2nr > "$W/$s.kaiju.summary.tsv"
  mv "$W/$s.kaiju.phylum.tsv" "$W/$s.kaiju.summary.tsv" "$W/$s.kaiju.log" "$O/"
  mv "$W/$s.kaiju.species.tsv" "$O/"          # written last: marks the sample complete
  rm -f "$f"
done
echo "[$(date '+%F %T')] DONE $(hostname -s)"
