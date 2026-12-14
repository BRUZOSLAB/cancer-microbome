#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# stress_a.sbatch
# Purpose: purity checks of the read-label bins (reni, endo_wga, lecl). Reads
#          only; writes to stress_test/.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch mags/stress_test/stress_a.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/mags/stress_test/stress_a.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# stress_a.sbatch - purity checks of the read-label bins (reni, endo_wga, lecl). Reads only; writes to stress_test/.
#SBATCH --job-name=c_stress_a
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/mags/stress_test/stress_a_%j.log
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
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
export LC_ALL=C
A=${COCKLE_ROOT}
C=$A/analysis_20261016/C_contam_misassign
M=$C/mags; O=$M/stress_test; T=${SLURM_CPUS_PER_TASK:-2}
W=$O/work; mkdir -p "$W"
declare -A REF=([reni]=GCF_000018885.1 [endo_wga]=GCF_000710775.1 [lecl]=GCF_020097395.1)
for g in reni endo_wga lecl; do
  ref=$C/refs/genomes/${REF[$g]}/genome.fna
  minimap2 -cx asm20 --secondary=no -t "$T" "$ref" "$M/$g/asm/final.contigs.fa" 2>/dev/null > "$W/$g.asm.paf"
  python "$O/stress_a.py" "$M/$g" "$W/$g.asm.paf" "$O"
  awk '{print $2}' "$M/$g/rrna.blastn.tsv" | sort -u > "$O/$g.rrna.ids"
  makeblastdb -in "$M/$g/asm/final.contigs.fa" -dbtype nucl -out "$W/$g.asm" > /dev/null
  echo "== $g: reference rRNA vs WHOLE assembly"
  blastn -query "$M/markers/${REF[$g]}.rrna.fna" -db "$W/$g.asm" -evalue 1e-20 -num_threads "$T" \
     -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" -max_target_seqs 20 | sort -k1,1 -k7,7gr
done
echo "== reni: rRNA reads in ALL refined reads of the six samples (no Kraken selection)"
for S in ICCE19_359F_HC ICCE19_363F_HC ENCE17_3569F NBCE19_4012F IWCE19_215F FACE17_1505F; do
  minimap2 -c -x sr --secondary=no -t "$T" "$M/markers/GCF_000018885.1.rrna.fna" \
    "$A/results/04_refined/$S.refined_1.fastq.gz" "$A/results/04_refined/$S.refined_2.fastq.gz" 2>/dev/null \
  | awk -v s="$S" 'BEGIN{OFS="\t"} ($4-$3)>=0.8*$2 {print s,$6,$10/$11}' >> "$W/reni.rrna_reads.tsv"
done
python - "$W/reni.rrna_reads.tsv" <<'E'
import sys, pandas as pd
r = pd.read_csv(sys.argv[1], sep="\t", header=None, names=["s", "gene", "id"])
r["b"] = pd.cut(r.id, [0, .9, .95, .97, .99, 1.01], right=False)
print(r.groupby(["gene", "b"], observed=False).size().unstack(fill_value=0).to_string())
print(r.groupby(["s", "gene"]).id.agg(["size", "median"]).to_string())
E
echo "== nt"
for g in reni endo_wga lecl; do
  cat "$O/$g.rrna.ids" "$O/$g.low_af.ids" "$O/$g.high_af.ids" "$O/$g.longest.ids" | sort -u > "$W/$g.query.ids"
  seqkit grep -f "$W/$g.query.ids" "$M/$g/asm/final.contigs.fa" | seqkit subseq -r 1:10000 > "$W/$g.query.fa"
done
cat "$W"/reni.query.fa | sed 's/^>/>reni|/' > "$W/q.fa"
cat "$W"/endo_wga.query.fa | sed 's/^>/>endo_wga|/' >> "$W/q.fa"
cat "$W"/lecl.query.fa | sed 's/^>/>lecl|/' >> "$W/q.fa"
grep -c '>' "$W/q.fa"
blastn -task megablast -word_size 20 -query "$W/q.fa" -db ${DB_DIR}/Blast_nt/nt -evalue 1e-10 -num_threads "$T" \
   -max_target_seqs 5 -max_hsps 2 -outfmt "6 qseqid sacc pident length qlen evalue bitscore stitle" > "$O/nt_hits.tsv"
echo finished
