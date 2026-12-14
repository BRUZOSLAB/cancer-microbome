#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# stress_b.sbatch
# Purpose: Kraken-free reassembly of the six Renibacterium samples: ALL refined
#          reads, no selection.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch mags/stress_test/stress_b.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/mags/stress_test/stress_b.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# stress_b.sbatch - Kraken-free reassembly of the six Renibacterium samples: ALL refined reads, no selection.
#SBATCH --job-name=c_stress_b
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/mags/stress_test/stress_b_%j.log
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
M=$C/mags; O=$M/stress_test; T=${SLURM_CPUS_PER_TASK:-8}
W=$O/work_b; mkdir -p "$W"
S="ICCE19_359F_HC ICCE19_363F_HC ENCE17_3569F NBCE19_4012F IWCE19_215F FACE17_1505F"
r1=""; r2=""
for s in $S; do r1+="$A/results/04_refined/$s.refined_1.fastq.gz,"; r2+="$A/results/04_refined/$s.refined_2.fastq.gz,"; done
rm -rf "$W/asm"
megahit -1 "${r1%,}" -2 "${r2%,}" -t "$T" -m 28000000000 --min-contig-len 1000 -o "$W/asm" --tmp-dir "$W" > "$W/megahit.log" 2>&1
rm -rf "$W/asm/intermediate_contigs"
for s in $S; do
  minimap2 -ax sr --secondary=no -t "$T" "$W/asm/final.contigs.fa" "$A/results/04_refined/$s.refined_1.fastq.gz" "$A/results/04_refined/$s.refined_2.fastq.gz" 2>/dev/null \
   | samtools view -F 0x904 - | cut -f3 | sort -T "$W" | uniq -c | awk '{print $2"\t"$1}' > "$W/$s.counts"
done
minimap2 -cx asm5 --secondary=no -t "$T" "$W/asm/final.contigs.fa" "$M/reni/bin.fa" 2>/dev/null > "$W/oldbin_vs_full.paf"
minimap2 -cx asm20 --secondary=no -t "$T" "$C/refs/genomes/GCF_000018885.1/genome.fna" "$W/asm/final.contigs.fa" 2>/dev/null > "$W/full_vs_ref.paf"
python "$O/stress_b.py" "$W" "$O" $S
makeblastdb -in "$W/asm/final.contigs.fa" -dbtype nucl -out "$W/full" > /dev/null
echo "== reference rRNA vs Kraken-free assembly"
blastn -query "$M/markers/GCF_000018885.1.rrna.fna" -db "$W/full" -evalue 1e-20 -num_threads "$T" \
   -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" -max_target_seqs 20 | sort -k1,1 -k7,7gr
for f in "$O"/unbiased_cluster_*.fa; do
  [[ -s $f ]] || continue
  echo "== $f"
  skani dist -t "$T" -q "$f" -r "$C/refs/genomes/GCF_000018885.1/genome.fna" "$M/reni/bin.fa" 2>/dev/null | cut -f3-5,6
  skani dist -t "$T" -q "$f" --ri "$M/gtdb_sketch" -n 3 2>/dev/null | cut -f3-6 || true
  makeblastdb -in "$f" -dbtype nucl -out "$W/cl" > /dev/null
  tblastn -query "$M/markers/GCF_000018885.1.markers.faa" -db "$W/cl" -evalue 1e-5 -num_threads "$T" -seg no \
     -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" -max_target_seqs 50 > "$f.markers.tsv"
  python - "$f.markers.tsv" <<'E'
import sys, pandas as pd
b = pd.read_csv(sys.argv[1], sep="\t", header=None, names=["q", "s", "pid", "len", "qlen", "e", "bits"])
b = b[b.len >= 0.5 * b.qlen]
top = b.groupby("q").pid.transform("max")
b2 = b[b.pid >= top - 15]
per = b2.groupby("q").s.nunique()
print("markers present", per.size, "of 56; duplicated (within 15 identity points of best)", int((per >= 2).sum()), "; median best aa id", round(b.groupby("q").pid.max().median(), 2))
E
done
echo finished
