#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# verify_genome.sbatch
# Purpose: second check of the Kraken-free Renibacterium bin, from the FASTA
#          with fresh tool runs.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && sbatch audit_figures/verify_genome.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/verify_genome.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# verify_genome.sbatch - second check of the Kraken-free Renibacterium bin, from the FASTA with fresh tool runs.
#SBATCH --job-name=h_vgenome
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-106
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/audit_figures
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/audit_figures/verify_genome_%j.log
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
C=${COCKLE_ROOT}/analysis_20261016/C_contam_misassign
M=$C/mags; B=$M/stress_test/unbiased_cluster_0.fa; R=$C/refs/genomes/GCF_000018885.1/genome.fna
W=$PWD/vg; mkdir -p "$W"
seqkit stats -a "$B"
seqkit fx2tab -n -i -l -g "$B" | sort -k2,2nr | head -3
echo "rRNA contig in bin (exact id):"; seqkit seq -n -i "$B" | grep -c -x k141_110843 || true
echo "== skani, bin vs reference and vs old bin"
skani dist -t 8 -q "$B" -r "$R" "$M/reni/bin.fa" 2>/dev/null | cut -f3-7
echo "== GTDB sketch, top hits"
skani search -t 8 -d "$M/gtdb_sketch" "$B" -n 3 2>/dev/null | cut -f3-6 || echo "skani search failed"
makeblastdb -in "$B" -dbtype nucl -out "$W/b" > /dev/null
echo "== rRNA vs bin"
blastn -query "$M/markers/GCF_000018885.1.rrna.fna" -db "$W/b" -evalue 1e-20 -num_threads 8 -outfmt "6 qseqid sseqid pident length qlen" | sort -k1,1 -k4,4nr | head -6
echo "== markers vs bin"
tblastn -query "$M/markers/GCF_000018885.1.markers.faa" -db "$W/b" -evalue 1e-5 -num_threads 8 -seg no -outfmt "6 qseqid sseqid pident length qlen bitscore" -max_target_seqs 50 > "$W/m.tsv"
python3 - "$W/m.tsv" <<'E'
import sys
from collections import defaultdict
h = defaultdict(list)
for l in open(sys.argv[1]):
    q, s, p, ln, ql, b = l.split("\t")
    if int(ln) >= .5 * int(ql):
        h[q].append((float(p), s))
print("markers with a hit:", len(h))
print("markers with >= 2 contigs at >= 70% identity:", sum(len({s for p, s in v if p >= 70}) >= 2 for v in h.values()))
print("markers with >= 2 contigs within 15 points of best:", sum(len({s for p, s in v if p >= max(x[0] for x in v) - 15}) >= 2 for v in h.values()))
print("lowest best identity:", sorted((max(x[0] for x in v), q) for q, v in h.items())[:3])
E
grep -c '>' "$M/markers/GCF_000018885.1.markers.faa"
echo "== old bin vs Kraken-free assembly"
awk '{b+=$4-$3; m+=$10; a+=$11; q[$1]=$2} END{for(k in q) t+=q[k]; print "aligned",b,"of",t,"; identity",m/a}' "$M/stress_test/work_b/oldbin_vs_full.paf"
awk '$2>0{n+=$2} END{print "old bin length from contigs table in PAF", n}' /dev/null
echo finished
