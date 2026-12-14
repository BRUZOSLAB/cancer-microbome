#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 04b_readlevel.sbatch
# Purpose: one array task per row of work/tasks.tsv (set, taxid, sample). 1.
#          clade_reads.py: read ids Kraken2 (std-16, conf 0.05) placed in the
#          genus clade, from verification_v3/kaiju_draw/<S>.k2calls.tsv.gz;
#          gate = report clade count. Cap 50,000 pairs. 2. seqkit grep the
#          pairs from results/04_refined (the reads Kraken2 classified;
#          04_dedup is their parent, before the adapter/poly-G re-trim and
#          second host screen).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && sbatch scripts/04b_readlevel.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/04b_readlevel.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 04b_readlevel.sbatch - one array task per row of work/tasks.tsv (set, taxid, sample).
#  1. clade_reads.py: read ids Kraken2 (std-16, conf 0.05) placed in the genus clade, from
#     verification_v3/kaiju_draw/<S>.k2calls.tsv.gz; gate = report clade count. Cap 50,000 pairs.
#  2. seqkit grep the pairs from results/04_refined (the reads Kraken2 classified; 04_dedup
#     is their parent, before the adapter/poly-G re-trim and second host screen).
#  3. For EVERY genome of the set in refs/references.tsv: minimap2 -x sr, primary
#     alignments only, NON-competitive (each genome on its own). Per mate: contig, pos,
#     reference span, aligned columns, query length, aligned query bases, NM, MAPQ.
# Output: readlevel/<set>/<sample>/{ids.txt,counts.tsv,<acc>.aln.tsv.gz,q_1.fa(mate-1 FASTA)}
#SBATCH --job-name=c_readlvl
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/C_contam_misassign/logs/04b_%A_%a.log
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
A=${A_ROOT:-${COCKLE_ROOT}}   # A_ROOT: staged mirror on another node (04c)
C=$A/analysis_20261016/C_contam_misassign
T=${SLURM_CPUS_PER_TASK:-8}
row=$(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$C/work/tasks.tsv")
set_=$(cut -f1 <<<"$row"); tid=$(cut -f2 <<<"$row"); S=$(cut -f3 <<<"$row")
O=$C/readlevel/$set_/$S; mkdir -p "$O"
[[ -s $O/done ]] && { echo "done already"; exit 0; }
W=$(mktemp -d ${TMPROOT:-${SCRATCH_DIR}}/c_rl_XXXXXX); trap 'rm -rf "$W"' EXIT
echo "[$(date '+%F %T')] $set_ $tid $S on $(hostname -s)"
read rep_n all_n kept_n < <(python3 -I "$C/scripts/clade_reads.py" "$A/results/05_kraken2/$S.kraken2.report" \
     "$A/verification_v3/kaiju_draw/$S.k2calls.tsv.gz" "$tid" "$O/ids.txt" 50000 "$S")
seqkit grep -j 2 -f "$O/ids.txt" "$A/results/04_refined/$S.refined_1.fastq.gz" -o "$W/q_1.fq"
seqkit grep -j 2 -f "$O/ids.txt" "$A/results/04_refined/$S.refined_2.fastq.gz" -o "$W/q_2.fq"
n1=$(grep -c '^+$' "$W/q_1.fq" || true)
seqkit fq2fa "$W/q_1.fq" -o "$O/q_1.fa"
seqkit fq2fa "$W/q_2.fq" -o "$O/q_2.fa"
printf "set\ttaxid\tsample\treport_clade_pairs\tperread_clade_pairs\tpairs_taken\tmate1_found\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$set_" "$tid" "$S" "$rep_n" "$all_n" "$kept_n" "$n1" > "$O/counts.tsv"
awk -F'\t' -v s="$set_" 'NR>1 && $1==s{print $5}' "$C/refs/references.tsv" | sort -u | while read -r acc; do
  minimap2 -ax sr --secondary=no -t "$T" "$C/refs/genomes/$acc/genome.fna" "$W/q_1.fq" "$W/q_2.fq" 2>/dev/null \
   | samtools view -F 0x904 - \
   | awk -F'\t' -v OFS='\t' '{nm=-1; for(i=12;i<=NF;i++) if($i~/^NM:i:/){split($i,a,":");nm=a[3]}
        alc=0; qa=0; q=0; rs=0; n="";
        for(j=1;j<=length($6);j++){c=substr($6,j,1); if(c~/[0-9]/){n=n c; continue} v=n+0; n="";
          if(c~/[M=X]/){alc+=v; qa+=v; q+=v; rs+=v} else if(c=="I"){alc+=v; qa+=v; q+=v}
          else if(c=="D"){alc+=v; rs+=v} else if(c=="S"){q+=v} else if(c=="N"){rs+=v}}
        m=and($2,64)?1:2; print $1, m, $3, $4, rs, alc, q, qa, nm, $5}' \
   | gzip > "$O/$acc.aln.tsv.gz"
done
echo done > "$O/done"
echo "[$(date '+%F %T')] finished: report $rep_n perread $all_n taken $kept_n"
