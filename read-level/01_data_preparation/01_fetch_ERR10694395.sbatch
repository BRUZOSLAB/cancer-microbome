#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 01_fetch_ERR10694395.sbatch
# Purpose: Fetch run ERR10694395 (PACE17_427F) from its ENA BAM, because the
#          ENA FASTQ mates of this run are out of step.
# Inputs:  ENA run ERR10694395; CaMi bin/fetch_unmapped.sh.
# Outputs: $COCKLE_ROOT/fastq_from_bam/manual/PACE17_427F_{1,2}.fastq.gz and
#          fetch log.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/01_fetch_ERR10694395.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Superseded: the run was later added to manifests/skipped_bam_only.tsv and fetched by the regular BAM route.
# ------------------------------------------------------------------------------
# =============================================================================
# 01_fetch_ERR10694395.sbatch (originally 07_fetch_ERR10694395_manual.sbatch)
# -----------------------------------------------------------------------------
# One-off recovery for ERR10694395 (PACE17_427F). Unlike the 65 runs in
# manifests/skipped_bam_only.tsv, ENA DOES publish FASTQ for this run — but the
# _1/_2 files are desynced from record #1 (R1 starts at spot 2, R2 at spot 1),
# so ~41% of records are unmatched singletons and every downstream "pair" built
# from them by position (fastp, etc.) is a mismatched mate. This run therefore
# does not belong in the BAM-only manifest (that would misrepresent why it's
# being fetched, and would perturb the documented "65 runs / 64 tumour" counts
# elsewhere in this pipeline) — it's fetched here directly with the same
# bin/fetch_unmapped.sh used by FETCH_BAM_ONLY, run outside Nextflow so it
# doesn't touch the live PROFILE session's resume cache.
#
# USE: sbatch 01_fetch_ERR10694395.sbatch
# =============================================================================
#SBATCH --job-name=fetch_ERR10694395
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/cockle-microbiome
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/fetch_ERR10694395_%j.out
#SBATCH --error=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/fetch_ERR10694395_%j.out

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
CODE="${CAMI_DIR:-$DATA/cockle-microbiome}"

export TMPDIR="$DATA/tmp"
case "$TMPDIR" in
    /scratch/*) ;;
    *) echo "ERROR: TMPDIR must be under /scratch. Got: $TMPDIR" >&2; exit 1 ;;
esac
mkdir -p "$TMPDIR" "$DATA/slurm_logs"

eval "$(${CONDA_BASE}/bin/conda shell.bash hook)"
conda activate "${CONDA_ENV}"

# Same output convention as fetch_bam_only.nf's publishDir (fastq_from_bam/),
# but written under a manual/ subdir so it never gets mistaken for a real
# BAM-only-manifest sample by parseBamReadyRows(), which only looks at rows
# from skipped_bam_only.tsv.
OUTDIR="$DATA/fastq_from_bam/manual"
mkdir -p "$OUTDIR"
export OUTDIR

cd "$CODE/bin"

echo "=============================================="
echo " node    : $(hostname)"
echo " job     : ${SLURM_JOB_ID}"
echo " OUTDIR  : ${OUTDIR}"
echo " TMPDIR  : ${TMPDIR}"
echo "=============================================="

bash fetch_unmapped.sh ERR10694395 PACE17_427F

echo "---- renaming to sample-code convention ----"
mv -v "$OUTDIR/ERR10694395_1.fastq.gz" "$OUTDIR/PACE17_427F_1.fastq.gz"
mv -v "$OUTDIR/ERR10694395_2.fastq.gz" "$OUTDIR/PACE17_427F_2.fastq.gz"
mv -v "$OUTDIR/ERR10694395.fetch.log"  "$OUTDIR/PACE17_427F.fetch.log"
[ -f "$OUTDIR/ERR10694395.idxstats" ] && mv -v "$OUTDIR/ERR10694395.idxstats" "$OUTDIR/PACE17_427F.idxstats" || true

echo "DONE."
