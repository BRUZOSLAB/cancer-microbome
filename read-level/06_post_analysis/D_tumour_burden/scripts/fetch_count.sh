#!/bin/bash
# ------------------------------------------------------------------------------
# fetch_count.sh
# Purpose: usage: sbatch --array=1-N%K fetch_count.sh <samples.tsv>
#          <regions.tsv> <setname> Range-fetches the region reads of each
#          sample's ENA-submitted BAM (aligned to cockle V1.2), runs samtools
#          mpileup (MAPQ>=20, BQ>=20, no BAQ) and stores A/C/G/T counts per
#          position.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && bash scripts/fetch_count.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/fetch_count.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/D_tumour_burden
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH -o /scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/D_tumour_burden/logs/fc_%A_%a.log
# usage: sbatch --array=1-N%K fetch_count.sh <samples.tsv> <regions.tsv> <setname>
# Range-fetches the region reads of each sample's ENA-submitted BAM (aligned to cockle V1.2),
# runs samtools mpileup (MAPQ>=20, BQ>=20, no BAQ) and stores A/C/G/T counts per position.
set -uo pipefail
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
P=${COCKLE_ROOT}/analysis_20261016/D_tumour_burden
E=${CONDA_BASE:-$HOME/miniforge3}/envs/${CONDA_ENV:-cancer}/bin
SAMP=$1; REG=$2; SET=$3
line=$(awk -v n=$((SLURM_ARRAY_TASK_ID+1)) 'NR==n' "$SAMP")
S=$(echo "$line" | cut -f1); U=$(echo "$line" | cut -f10)
OUT=$P/work/counts/$SET; mkdir -p $OUT
[ -s $OUT/$S.npy ] && { echo "exists $S"; exit 0; }
T=$P/work/tmp/$SET.$S; rm -rf $T; mkdir -p $T; cd $T
t0=$(date +%s)
for try in 1 2 3 4 5 6; do curl -sSf --retry 3 --connect-timeout 30 -o idx.bai "$U.bai" && break; sleep $((30*try)); done
[ -s idx.bai ] || { echo "FETCH FAILED (bai) $S"; exit 1; }
i=0
while read c s e; do
  i=$((i+1)); ok=0
  for try in 1 2 3 4 5 6; do
    if $E/samtools view -b -o r$i.bam -X "$U" idx.bai "$c:$s-$e" && $E/samtools quickcheck r$i.bam; then ok=1; break; fi
    echo "retry $S $c:$s-$e #$try"; rm -f r$i.bam; sleep $((30*try))
  done
  [ $ok = 1 ] || { echo "FETCH FAILED $S $c:$s-$e"; exit 1; }
done < $REG
if [ $i -gt 1 ]; then $E/samtools cat -o r.bam $(seq -f "r%g.bam" 1 $i); else mv r1.bam r.bam; fi
t1=$(date +%s)
$E/samtools index r.bam
$E/samtools mpileup -B -q 20 -Q 20 -d 100000 r.bam 2>/dev/null | $E/python -I $P/scripts/pileup_counts.py $REG $OUT/$S.tmp.npy && mv $OUT/$S.tmp.npy $OUT/$S.npy
t2=$(date +%s)
echo -e "$S\t$(stat -c %s r.bam)\tfetch_s=$((t1-t0))\tcount_s=$((t2-t1))" | tee -a $OUT/_timing.tsv
cd $P; rm -rf $T
