#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 13_assemble_biiv1.sbatch
# Purpose: BiIV1 assembly confirmation (geNomad/CheckV not installed: contigs
#          are checked by BLAST against the BiIV1 reference and against nt
#          instead). Task 0 : unbiased full MEGAHIT assembly of
#          EUCE18_1027H-wga (all non-host reads). Task 1..N : recruited
#          assembly: read pairs with any loose (>=90% id, >=50% cover) BiIV1
#          hit, pulled from the non-host reads and assembled with MEGAHIT
#          (reference-recruited, so biased towards BiIV1-like sequence; used
#          for identity/breadth only).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && sbatch scripts/13_assemble_biiv1.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/13_assemble_biiv1.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --job-name=F_asm
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/F_parasite_viral/logs/asm_%A_%a.log
# BiIV1 assembly confirmation (geNomad/CheckV not installed: contigs are checked by BLAST against
# the BiIV1 reference and against nt instead).
# Task 0      : unbiased full MEGAHIT assembly of EUCE18_1027H-wga (all non-host reads).
# Task 1..N   : recruited assembly: read pairs with any loose (>=90% id, >=50% cover) BiIV1 hit,
#               pulled from the non-host reads and assembled with MEGAHIT (reference-recruited, so
#               biased towards BiIV1-like sequence; used for identity/breadth only).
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
export ROOT=${COCKLE_ROOT} F=${COCKLE_ROOT}/analysis_20261016/F_parasite_viral
B=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
D=$ROOT/results/04_dedup
s=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $F/assembly/samples_biiv1.txt)
O=$F/assembly/$s
mkdir -p $O
T=$(mktemp -d /tmp/F_asm_XXXX)
if [ "$SLURM_ARRAY_TASK_ID" -eq 0 ]; then
  mode=full
  $B/megahit -t $SLURM_CPUS_PER_TASK -m 0.8 --min-contig-len 500 -1 $D/$s.nonhost_1.fastq.gz -2 $D/$s.nonhost_2.fastq.gz -o $T/mh --tmp-dir $T
else
  mode=recruited
  zcat $F/maps/$s.mates.tsv.gz | awk -F'\t' 'NR>1 && $6=="BiIV1"{print $1}' | sort -u > $T/names.txt
  $B/seqkit grep -f $T/names.txt $D/$s.nonhost_1.fastq.gz -o $T/r1.fq
  $B/seqkit grep -f $T/names.txt $D/$s.nonhost_2.fastq.gz -o $T/r2.fq
  $B/megahit -t $SLURM_CPUS_PER_TASK --min-contig-len 300 -1 $T/r1.fq -2 $T/r2.fq -o $T/mh --tmp-dir $T
fi
cp $T/mh/final.contigs.fa $O/contigs.fa
$B/seqkit stats -a $O/contigs.fa > $O/contigs.stats.tsv
# contigs vs BiIV1 reference
$B/blastn -query $O/contigs.fa -subject $F/refs/raw/PQ846775.1.fasta -outfmt "6 qseqid qlen sseqid pident length qstart qend sstart send evalue bitscore" -evalue 1e-20 > $O/contigs_vs_BiIV1.tsv
echo -e "$s\t$mode" > $O/mode.txt
rm -rf $T
echo OK
