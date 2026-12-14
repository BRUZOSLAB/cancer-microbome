#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_refine.sbatch
# Purpose: Per sample (array task): re-trim with explicit TruSeq adapters,
#          poly-G trim, 50 bp floor and low-complexity filter; screen again
#          against host_v2 (coverage >= 0.50, divergence <= 0.10); then Kraken
#          2 + Bracken at one or more confidences.
# Inputs:  results/04_dedup/<sample>.nonhost_{1,2}.fastq.gz (staged);
#          host_v2.sr.mmi; Kraken 2 standard-16.
# Outputs: results/04_refined/ (refined reads, refine.stats.tsv, fastp and
#          minimap2 logs); 05_kraken2/, 06_bracken/ (MODE=full) or
#          provenance/kraken2_confidence_sweep/conf_<c>/ (MODE=multi).
# Run:     sbatch -w <node> --array=1-N%14 --export=ALL,MODE=multi,LIST=<file>,CONFS="0 0.05 0.1 0.2" read-level/02_refinement/02_refine.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
# =============================================================================
# 02_refine.sbatch — re-filter the published non-host reads, then re-classify
# -----------------------------------------------------------------------------
# One array task per sample. Input: results/04_dedup (never modified).
# Output: results/04_refined onward (results/01-04_dedup stay as the record of run 1).
#
#   1. fastp with the TruSeq adapters given explicitly, poly-G trimming, a 50 bp
#      length floor and the low-complexity filter. Run 1 gave fastp no adapter,
#      so 10-30 bp inserts kept their adapter read-through and became the
#      "Xanthomonas euvesicatoria" / "Mycobacterium canetti" signal (trap 38).
#   2. Host screen again, against V1.2 + xbCerEdul1.1 primary + alternate
#      haplotype (reference/host_v2, microbial windows masked), with the same
#      rule as the pipeline (bin/keep_nonhost.sh: cov >= 0.50, div <= 0.10).
#      Reads that carried adapter covered < 50% of their length on the host and
#      were kept as non-host; trimmed, they now align.
#   3. Kraken2 + Bracken with the pipeline's flags, at the confidence(s) given.
#
# MODE=multi  CONFS="0 0.05 0.1 0.2"  -> results/provenance/kraken2_confidence_sweep/conf_<c>/{05_kraken2,06_bracken}
# MODE=full   CONFS="<one value>"     -> results/{05_kraken2,06_bracken}
# Refined reads are made once and reused (step 1-2 skipped when complete).
#
# Runs on any node that holds a staged copy (stage_to_node.sh). Output stays
# node-local until harvested back to the archive.
# USE: sbatch -w <node> --array=1-N%14 --export=ALL,MODE=multi,LIST=<file>,CONFS="0 0.05 0.1 0.2" 02_refine.sbatch
# =============================================================================
#SBATCH --job-name=cockle_refine
#SBATCH --partition=slurm
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/cockle_refine
#SBATCH --output=/scratch/ahakimzadeh/cockle_refine/logs/refine_%A_%a.out
#SBATCH --error=/scratch/ahakimzadeh/cockle_refine/logs/refine_%A_%a.out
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
P=${ROOT:-${SCRATCH_DIR}/cockle_refine}   # node-local copy made by stage_to_node.sh
CODE=$P
IN=$P/in/04_dedup
RES=$P/results
HOST=$P/ref/host_v2.sr.mmi
DB=$P/kraken2_db/standard_16gb_20250402
T=${SLURM_CPUS_PER_TASK:-8}
: "${MODE:?MODE=pilot|full}" "${LIST:?LIST=sample list}" "${CONFS:?CONFS=...}"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$S" ]] || { echo "no sample at line $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
[[ -s "$HOST" ]] || { echo "host index missing: $HOST" >&2; exit 1; }
echo "[$(date '+%F %T')] $S on $(hostname -s)  mode=$MODE confs=$CONFS"

R=$RES/04_refined; mkdir -p "$R"
W=$P/tmp/refine_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"
trap 'rm -rf "$W"' EXIT
export TMPDIR=$W

pairs() { local n; n=$(seqkit stats -T -j 2 "$1" | awk 'NR==2{print $4}'); echo "${n:-0}"; }

if [[ ! -s "$R/$S.refine.stats.tsv" ]]; then
  i1=$IN/$S.nonhost_1.fastq.gz; i2=$IN/$S.nonhost_2.fastq.gz
  # Tasks may start while staging is still copying. rsync renames a file into
  # place only when it is complete, so wait for both names (at most 3 h).
  for _ in $(seq 360); do [[ -s "$i1" && -s "$i2" ]] && break; sleep 30; done
  [[ -s "$i1" && -s "$i2" ]] || { echo "input missing for $S" >&2; exit 1; }
  gzip -t "$i1" "$i2" || { echo "input corrupt for $S" >&2; exit 1; }

  fastp --thread "$T" --dont_eval_duplication \
        -i "$i1" -I "$i2" -o "$W/t_1.fq.gz" -O "$W/t_2.fq.gz" \
        --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        --trim_poly_g --length_required 50 --low_complexity_filter \
        -j "$W/$S.refine.fastp.json" -h /dev/null 2> "$W/$S.refine.fastp.log"

  minimap2 -ax sr -t "$T" "$HOST" "$W/t_1.fq.gz" "$W/t_2.fq.gz" 2> "$W/$S.refine.minimap2.log" \
    | samtools view -@ 2 -h -F 0x900 - \
    | MIN_COV=0.50 MAX_DIV=0.10 MIN_MAPQ=0 "$CODE/bin/keep_nonhost.sh" \
    | samtools collate -@ 2 -O -u - \
    | samtools fastq -@ 2 -1 "$W/r_1.fq.gz" -2 "$W/r_2.fq.gz" -0 /dev/null -s /dev/null -n -c 6

  gzip -t "$W/r_1.fq.gz" "$W/r_2.fq.gz"
  n_in=$(pairs "$i1"); n_trim=$(pairs "$W/t_1.fq.gz"); n_out=$(pairs "$W/r_1.fq.gz")
  n_out2=$(pairs "$W/r_2.fq.gz")
  [[ "$n_out" == "$n_out2" ]] || { echo "mate counts differ: $n_out vs $n_out2" >&2; exit 1; }

  mv "$W/r_1.fq.gz" "$R/$S.refined_1.fastq.gz"
  mv "$W/r_2.fq.gz" "$R/$S.refined_2.fastq.gz"
  mv "$W/$S.refine.fastp.json" "$W/$S.refine.fastp.log" "$W/$S.refine.minimap2.log" "$R/"
  printf 'sample\tpairs_in\tpairs_after_fastp\tpairs_after_host_v2\n%s\t%s\t%s\t%s\n' \
         "$S" "$n_in" "$n_trim" "$n_out" > "$R/$S.refine.stats.tsv"
fi
cat "$R/$S.refine.stats.tsv"
r1=$R/$S.refined_1.fastq.gz; r2=$R/$S.refined_2.fastq.gz

for C in $CONFS; do
  if [[ "$MODE" == multi ]]; then O=$RES/provenance/kraken2_confidence_sweep/conf_$C; else O=$RES; fi
  mkdir -p "$O/05_kraken2" "$O/06_bracken"
  kraken2 --db "$DB" --threads "$T" --paired --memory-mapping --confidence "$C" \
          --report "$W/$S.kraken2.report" --output /dev/null "$r1" "$r2" 2> "$W/$S.kraken2.log"
  for L in G S; do
    n=$([[ $L == G ]] && echo genus || echo species)
    bracken -d "$DB" -i "$W/$S.kraken2.report" -o "$W/$S.bracken.$n.tsv" -r 150 -l $L -t 10 \
            2> "$W/$S.bracken.$n.log" || : > "$W/$S.bracken.$n.tsv"
    mv "$W/$S.bracken.$n.tsv" "$W/$S.bracken.$n.log" "$O/06_bracken/"
  done
  rm -f "$W"/*_bracken_*.kreport
  mv "$W/$S.kraken2.report" "$W/$S.kraken2.log" "$O/05_kraken2/"
done
echo "[$(date '+%F %T')] DONE $S"
