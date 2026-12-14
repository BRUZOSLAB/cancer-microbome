#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# m2_assemble.sbatch
# Purpose: one array task per row of mags/groups.tsv. 1. reads: per sample, all
#          pairs Kraken2 placed in the target genus clade (clade_reads.py, no
#          cap) + a seeded random margin of unclassified pairs (not in k2calls;
#          cap per sample), from results/04_refined. T.ids / U.ids keep the
#          labels. 2. MEGAHIT 1.2.9 (co-assembly over the group's samples),
#          contigs >= 1,000 bp. 3. map the input reads back (minimap2 -x sr,
#          primary) -> m3_bin.py (read-label bin + coverage).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch scripts/m2_assemble.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m2_assemble.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# m2_assemble.sbatch - one array task per row of mags/groups.tsv.
#  1. reads: per sample, all pairs Kraken2 placed in the target genus clade (clade_reads.py, no cap)
#     + a seeded random margin of unclassified pairs (not in k2calls; cap per sample), from
#     results/04_refined. T.ids / U.ids keep the labels.
#  2. MEGAHIT 1.2.9 (co-assembly over the group's samples), contigs >= 1,000 bp.
#  3. map the input reads back (minimap2 -x sr, primary) -> m3_bin.py (read-label bin + coverage).
#  4. QC: tblastn of marker proteins (ribosomal proteins + rpoB rpoC gyrB recA dnaK infB) and
#     blastn of 16S/23S of a reference genome against the bin.
#  (skani naming is m4_skani.sbatch, after the GTDB sketch m0 exists)
#SBATCH --job-name=c_mag
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/m2_%A_%a.log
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
export LC_ALL=C
A=${COCKLE_ROOT}
C=$A/analysis_20261016/C_contam_misassign
M=$C/mags
T=${SLURM_CPUS_PER_TASK:-8}
row=$(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$M/groups.tsv")
grp=$(cut -f1 <<<"$row"); tid=$(cut -f2 <<<"$row"); taxon=$(cut -f3 <<<"$row")
samples=$(cut -f4 <<<"$row" | tr ',' ' '); cap=$(cut -f5 <<<"$row")
case $grp in reni) mref=GCF_000018885.1;; lecl) mref=GCF_020097395.1;; endo*) mref=GCF_000710775.1;; *) mref=GCF_000005845.2;; esac
D=$M/$grp; mkdir -p "$D"; [[ -s $D/done ]] && { echo "done already"; exit 0; }
mkdir -p "$C/work/tmp"; W=$(mktemp -d "$C/work/tmp/c_mag_XXXXXX"); trap 'rm -rf "$W"' EXIT
echo "[$(date '+%F %T')] $grp $taxon $tid: $samples"
: > "$D/T.ids"; : > "$D/U.ids"; : > "$W/r1.fq"; : > "$W/r2.fq"
printf "sample\ttarget_pairs\tunclassified_pairs_taken\n" > "$D/reads.tsv"
for S in $samples; do
  r1=$A/results/04_refined/$S.refined_1.fastq.gz; r2=$A/results/04_refined/$S.refined_2.fastq.gz
  python3 -I "$C/scripts/clade_reads.py" "$A/results/05_kraken2/$S.kraken2.report" \
      "$A/verification_v3/kaiju_draw/$S.k2calls.tsv.gz" "$tid" "$W/t.ids" 100000000 "$S" > /dev/null
  zcat "$A/verification_v3/kaiju_draw/$S.k2calls.tsv.gz" | cut -f1 | sort -u -T "$W" > "$W/cls.ids"
  seqkit seq -n -i "$r1" | sort -u -T "$W" | comm -23 - "$W/cls.ids" > "$W/unc_all.ids"
  shuf -n "$cap" --random-source=<(yes "$S") "$W/unc_all.ids" > "$W/u.ids" || true
  cat "$W/t.ids" "$W/u.ids" > "$W/want.ids"
  seqkit grep -j 2 -f "$W/want.ids" "$r1" >> "$W/r1.fq"
  seqkit grep -j 2 -f "$W/want.ids" "$r2" >> "$W/r2.fq"
  cat "$W/t.ids" >> "$D/T.ids"; cat "$W/u.ids" >> "$D/U.ids"
  printf "%s\t%s\t%s\n" "$S" "$(wc -l < "$W/t.ids")" "$(wc -l < "$W/u.ids")" >> "$D/reads.tsv"
done
rm -rf "$D/asm"
megahit -1 "$W/r1.fq" -2 "$W/r2.fq" -t "$T" -m 28000000000 --min-contig-len 1000 -o "$D/asm" --tmp-dir "$W" > "$D/megahit.log" 2>&1
rm -rf "$D/asm/intermediate_contigs"
minimap2 -ax sr --secondary=no -t "$T" "$D/asm/final.contigs.fa" "$W/r1.fq" "$W/r2.fq" 2>/dev/null \
  | samtools view -F 0x904 - | cut -f1,3 > "$D/map.tsv"
python "$C/scripts/m3_bin.py" "$D"
# QC
if [[ -s $D/bin.fa ]]; then
  makeblastdb -in "$D/bin.fa" -dbtype nucl -out "$W/bin" > /dev/null
  tblastn -query "$M/markers/$mref.markers.faa" -db "$W/bin" -evalue 1e-5 -num_threads "$T" -seg no \
     -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" -max_target_seqs 50 > "$D/markers.tblastn.tsv"
  blastn -query "$M/markers/$mref.rrna.fna" -db "$W/bin" -evalue 1e-20 -num_threads "$T" \
     -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" -max_target_seqs 50 > "$D/rrna.blastn.tsv"
fi
echo done > "$D/done"
echo "[$(date '+%F %T')] $grp finished"
