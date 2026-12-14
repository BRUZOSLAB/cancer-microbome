#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_kraken.sbatch
# Purpose: Kraken 2 leg: rerun with per-read output (report must be
#          byte-identical), reads per unit clade, seeded BLAST draw.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/02_kraken.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 02_kraken.sbatch — Kraken2 leg: per-read calls + the BLAST query draw
# -----------------------------------------------------------------------------
# One array task per sample (line N of LIST).
#   1. Kraken2 standard-16, confidence 0.05, the pipeline's flags, on the refined
#      reads, now with --output (per-read calls).
#   2. The new report must be byte-identical to results/05_kraken2. If not,
#      the task FAILS (exit 1) and leaves <S>.report_check = MISMATCH plus the
#      diff: no sample is ever dropped silently; it is investigated and rerun.
#   3. 02_clade_reads.py: reads inside every unit clade (gate: per-read counts
#      == report clade counts), and the seeded draw of <= 20 reads per unit.
#   4. Mate 1 of the drawn reads -> <S>.blastq.fa (BLAST leg input).
#   5. <S>.kraken.done is written last; a task with a .done file is skipped, so
#      resubmitting the same array only reruns the missing samples.
#
# A (data root): the archive on slurm-406 by default; on another node a staged
# mirror with the same layout (run_remote.sh), harvested back to 406.
# Output: $A/verification_v3/kraken/<S>.{report,log,report_check,k2reads.tsv.gz,
#         k2check.tsv,blastq.map.tsv,blastq.ids,blastq.fa,kraken.done}
# USE: sbatch -w <node> --array=1-N%10 --export=ALL,A_ROOT=<root>,LIST=<file> 02_kraken.sbatch
#      (run_remote.sh builds this line; see RUNBOOK.md)
# =============================================================================
#SBATCH --job-name=v3_kraken
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/v3_kraken_%A_%a.out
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
A=${A_ROOT:-${COCKLE_ROOT}}
V=$A/verification_v3
DB=$A/kraken2_db/standard_16gb_20250402
T=${SLURM_CPUS_PER_TASK:-8}
: "${LIST:?LIST=sample list}"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$S" ]] || { echo "no sample at line $SLURM_ARRAY_TASK_ID of $LIST" >&2; exit 1; }
K=$V/kraken; mkdir -p "$K"
if [[ -s $K/$S.kraken.done ]]; then echo "$S already done"; exit 0; fi
W=$V/tmp/k2_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
export TMPDIR=$W
echo "[$(date '+%F %T')] $S on $(hostname -s)"
r1=$A/results/04_refined/$S.refined_1.fastq.gz; r2=$A/results/04_refined/$S.refined_2.fastq.gz
old=$A/results/05_kraken2/$S.kraken2.report
for f in "$r1" "$r2" "$old" "$DB/hash.k2d" "$V/units/units.tsv"; do
  [[ -s $f ]] || { echo "input missing: $f" >&2; exit 1; }
done

# 1. Kraken2 with per-read output (flags as results, plus --output)
kraken2 --db "$DB" --memory-mapping --threads "$T" --confidence 0.05 --paired --gzip-compressed \
        --report "$W/$S.report" --output "$W/out.k2" "$r1" "$r2" 2> "$W/$S.log"

# 2. the report must equal the one the atlas used
if cmp -s "$W/$S.report" "$old"; then
  echo match > "$W/$S.report_check"
else
  echo MISMATCH > "$W/$S.report_check"
  diff "$old" "$W/$S.report" > "$K/$S.report.diff" || true
  mv "$W/$S.report" "$W/$S.log" "$W/$S.report_check" "$K/"
  echo "REPORT MISMATCH for $S: see $K/$S.report.diff" >&2
  exit 1
fi
rm -f "$K/$S.report.diff"

# 3. classified reads (read id, taxid) -> clade members, gate, BLAST draw
awk -F'\t' '$1=="C"{print $2"\t"$3}' "$W/out.k2" > "$W/classified.tsv"
rm -f "$W/out.k2"
python3 "$V/scripts/02_clade_reads.py" "$S" "$W/$S.report" "$W/classified.tsv" "$V/units/units.tsv" "$W" 20

# 4. mate 1 of the drawn reads; every drawn id must be found exactly once
if [[ -s $W/$S.blastq.ids ]]; then   # 2 samples have no detected unit at all
  seqkit grep -j 2 -f "$W/$S.blastq.ids" "$r1" -o "$W/q.fq"
  seqkit fq2fa "$W/q.fq" -o "$W/$S.blastq.fa"
else
  : > "$W/$S.blastq.fa"
fi
want=$(wc -l < "$W/$S.blastq.ids"); got=$(grep -c '^>' "$W/$S.blastq.fa" || true)
[[ "$want" == "$got" ]] || { echo "drawn $want reads, fetched $got from mate 1" >&2; exit 1; }

# 5. publish (done marker last)
for x in report log report_check k2reads.tsv.gz k2check.tsv blastq.map.tsv blastq.ids blastq.fa; do
  mv "$W/$S.$x" "$K/"
done
printf '%s\t%s\t%s\t%s\n' "$S" "$(hostname -s)" "$(date '+%F %T')" "$got" > "$K/$S.kraken.done"
echo "[$(date '+%F %T')] DONE $S ($got BLAST queries)"
