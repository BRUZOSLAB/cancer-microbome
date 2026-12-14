#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 01_noise_floor.sbatch
# Purpose: Host noise floor: classify certain-host reads (escaped cockle reads
#          and reads simulated from host_v2) at confidence 0, 0.05 and 0.1;
#          every bacterial call is false.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/02_verification_v2/scripts/01_noise_floor.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
# =============================================================================
# 01_noise_floor.sbatch — how many "bacteria" does pure cockle DNA produce?
# -----------------------------------------------------------------------------
# The August calibration (nextflow.config, trap 22) measured this only for
# standard-16 at confidence 0 and 0.1, on one pilot sample, before the adapter
# fix and the second host screen. results uses confidence 0.05, which was
# never measured. This job measures it on two kinds of certain-host reads:
#
#   escaped  Real reads removed by the second host screen, one sample per
#            country (escaped_host.txt). These are cockle reads that got past
#            V1.2 in run 1: the realistic model of what can still leak.
#            Rebuilt exactly as 02_refine did (same fastp), then
#            removed = trimmed pairs minus refined pairs. 200k pairs/sample.
#   sim      2M simulated pairs from reference/host_v2 (all three assemblies,
#            microbial windows masked), with 1% SNPs and 0.2% base errors to
#            mimic a polymorphic host that differs from the reference.
#
# Each set goes through Kraken2 standard-16 at confidence 0, 0.05 and 0.1 with
# the pipeline flags. Every bacterial call here is false by construction.
# Output: verification_v2/noise/<set>.conf<c>.report  (+ read counts)
# =============================================================================
#SBATCH --job-name=noise_floor
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/verification_v2/logs/noise_%j.out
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
A=${COCKLE_ROOT}
V=$A/verification_v2
O=$V/noise; mkdir -p "$O"
DB=$A/kraken2_db/standard_16gb_20250402
T=${SLURM_CPUS_PER_TASK:-16}
W=$V/tmp/noise_$SLURM_JOB_ID; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
echo "[$(date '+%F %T')] start on $(hostname -s)"

# --- escaped host reads ------------------------------------------------------
if [[ ! -s $O/escaped_1.fq.gz ]]; then
  : > "$O/escaped.per_sample.tsv"
  while read -r S; do
    fastp --thread "$T" --dont_eval_duplication \
          -i "$A/results/04_dedup/$S.nonhost_1.fastq.gz" -I "$A/results/04_dedup/$S.nonhost_2.fastq.gz" \
          -o "$W/t_1.fq.gz" -O "$W/t_2.fq.gz" \
          --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
          --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
          --trim_poly_g --length_required 50 --low_complexity_filter \
          -j /dev/null -h /dev/null 2> /dev/null
    seqkit seq -n -i "$A/results/04_refined/$S.refined_1.fastq.gz" > "$W/keep.ids"
    seqkit grep -j 4 -v -f "$W/keep.ids" "$W/t_1.fq.gz" | seqkit seq -n -i \
      | shuf -n 200000 --random-source=<(yes) > "$W/esc.ids"
    seqkit grep -f "$W/esc.ids" "$W/t_1.fq.gz" | sed "s/^@/@${S}:/" | gzip >> "$O/escaped_1.fq.gz"
    seqkit grep -f "$W/esc.ids" "$W/t_2.fq.gz" | sed "s/^@/@${S}:/" | gzip >> "$O/escaped_2.fq.gz"
    printf "%s\t%s\n" "$S" "$(wc -l < "$W/esc.ids")" >> "$O/escaped.per_sample.tsv"
    echo "[$(date '+%F %T')] escaped $S $(wc -l < "$W/esc.ids")"
  done < "$V/escaped_host.txt"
  # Sanity: fed back through the host screen, nearly every escaped read must
  # still be host (it was removed by exactly this rule).
  minimap2 -ax sr -t "$T" "$A/reference/host_v2/host_v2.sr.mmi" "$O/escaped_1.fq.gz" "$O/escaped_2.fq.gz" 2>/dev/null \
    | samtools view -h -F 0x900 - \
    | MIN_COV=0.50 MAX_DIV=0.10 MIN_MAPQ=0 "$A/cockle-microbiome/bin/keep_nonhost.sh" \
    | samtools view -c -F 0x4 - > "$O/escaped.recheck_nonhost_mates.txt" || true
fi

# --- simulated host reads ------------------------------------------------------
if [[ ! -s $O/sim_1.fq.gz ]]; then
  zcat "$A/reference/host_v2/host_v2.masked.fa.gz" > "$W/host.fa"
  wgsim -S 7 -N 2000000 -1 150 -2 150 -d 350 -s 50 -e 0.002 -r 0.01 -R 0.1 \
        "$W/host.fa" "$W/s_1.fq" "$W/s_2.fq" > /dev/null
  gzip -c "$W/s_1.fq" > "$O/sim_1.fq.gz"; gzip -c "$W/s_2.fq" > "$O/sim_2.fq.gz"
  rm -f "$W/host.fa" "$W/s_1.fq" "$W/s_2.fq"
fi

# --- Kraken2 at each confidence -----------------------------------------------
for set in escaped sim; do
  echo -e "$set\t$(seqkit stats -T "$O/${set}_1.fq.gz" | awk 'NR==2{print $4}')" >> "$O/pairs.tsv"
  for c in 0 0.05 0.1; do
    [[ -s $O/$set.conf$c.report ]] && continue
    kraken2 --db "$DB" --threads "$T" --confidence "$c" --paired --gzip-compressed \
            --report "$O/$set.conf$c.report" --output "$W/out.k2" \
            "$O/${set}_1.fq.gz" "$O/${set}_2.fq.gz" 2> "$O/$set.conf$c.log"
    # keep per-read calls of classified reads only (small), for tracing genera
    awk -F'\t' '$1=="C"' "$W/out.k2" | gzip > "$O/$set.conf$c.classified.k2.gz"
    echo "[$(date '+%F %T')] kraken2 $set conf $c done"
  done
done
echo "[$(date '+%F %T')] done" > "$O/DONE"
