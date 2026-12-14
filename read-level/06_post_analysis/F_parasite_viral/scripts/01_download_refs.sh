#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 01_download_refs.sh
# Purpose: T10/T11: download the fixed, versioned parasite/virus/decoy
#          reference panel. Every sequence is pinned to accession.version; md5
#          + download date go to references.tsv. Downloads land in refs/raw/
#          (untrusted data, never executed).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && bash scripts/01_download_refs.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/01_download_refs.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# T10/T11: download the fixed, versioned parasite/virus/decoy reference panel.
# Every sequence is pinned to accession.version; md5 + download date go to references.tsv.
# Downloads land in refs/raw/ (untrusted data, never executed).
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
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/mnt/slurm-406/ahakimzadeh/Alicia_nature_data}")"
F=${COCKLE_ROOT}/analysis_20261016/F_parasite_viral
RAW=$F/refs/raw
mkdir -p "$RAW"
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
TODAY=$(date +%F)
MAN=$F/refs/download_manifest.tsv
echo -e "group\torganism\taccession\tkind\trole\tsource_url\tfile\tdownload_date\tmd5" > "$MAN"

# group  organism  accession  kind  role  ftp_dir(for assemblies)
ASSEMBLIES=$(cat <<'EOF'
Perkinsus	Perkinsus marinus	GCA_978019715.1	genome	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/978/019/715/GCA_978019715.1_marinus
Perkinsus	Perkinsus olseni	GCA_978019485.1	genome	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/978/019/485/GCA_978019485.1_atlanticus
Perkinsus	Perkinsus chesapeaki	GCA_978019755.1	genome	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/978/019/755/GCA_978019755.1_chesapeaki
Marteilia	Marteilia pararefringens	GCA_039583845.1	genome(MAG)	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/039/583/845/GCA_039583845.1_UU_MPar_1
Haplosporidia	Haplosporidium nelsoni	GCA_055256115.1	genome	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/055/256/115/GCA_055256115.1_ASM5525611v1
Mikrocytos	Mikrocytos mackini	GCA_030180075.1	genome	target	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/030/180/075/GCA_030180075.1_Mmack_1.0
Bonamia	Bonamia ostreae	GCA_040357525.1	genome	control	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/040/357/525/GCA_040357525.1_UU_BOst_1
EOF
)

# group  organism  accession  kind  role
NUCCORE=$(cat <<'EOF'
Marteilia	Marteilia cochillia	ON320525.1	rRNA operon (SSU-ITS-LSU, complete)	target
Marteilia	Marteilia cochillia	KF278722.1	IGS + 18S complete + ITS1 partial	target
Marteilia	Marteilia cocosarum	PP853071.1	rRNA operon (ETS-SSU-ITS-LSU)	target
Marteilia	Marteilia cocosarum (as Marteilia sp. ISk-2020a)	ON320534.1	rRNA operon (SSU-ITS-LSU, complete)	target
Marteilia	Marteilia refringens	PP549152.1	rRNA operon (ETS-SSU-ITS-LSU)	target
Haplosporidia	Minchinia sp. ex Cerastoderma edule (M. mercenariae-like)	KY522821.1	18S partial	target
Haplosporidia	Minchinia sp. RCKerr-2022a (ex C. edule, Wales)	ON792576.1	18S partial	target
Haplosporidia	Minchinia mercenariae	FJ518816.1	18S partial	target
Haplosporidia	Haplosporidium edule	DQ458793.1	18S partial	target
Haplosporidia	Haplosporida sp. (ex C. edule, Wales)	ON792594.1	18S partial	target
Haplosporidia	Haplosporidium nelsoni	X74131.1	18S	target
Mikrocytos	Mikrocytos mackini	AF477623.1	18S partial	target
Mikrocytos	Mikrocytos mytilicoli	MT822487.1	rRNA operon (SSU-ITS-LSU partial)	target
Bonamia	Bonamia ostreae	ON320510.1	rRNA operon (SSU-ITS-LSU, complete)	control
Bonamia	Bonamia exitiosa	JF831807.1	18S	control
Perkinsus	Perkinsus olseni (as P. atlanticus)	AF509333.1	rRNA operon (5S-SSU-ITS-LSU)	target
BiIV1	Bivalve iridovirus 1	PQ846775.1	virus genome (complete)	target_virus
OsHV-1	Ostreid herpesvirus 1	NC_005881.2	virus genome (complete, RefSeq)	control_virus
decoy_host	Cerastoderma edule	NC_035728.1	mitochondrion complete	decoy
decoy_host	Cerastoderma edule	KC429384.1	18S rRNA	decoy
decoy_host	Cerastoderma edule	KC429492.1	28S rRNA	decoy
decoy_host	Cerastoderma edule	FJ179536.1	28S rRNA	decoy
decoy_host	Cerastoderma edule	PV588631.1	ITS1-5.8S-ITS2-LSU	decoy
decoy_host	Cerastoderma edule	PV588642.1	LSU rRNA	decoy
decoy_host	Cerastoderma edule	MZ709991.1	18S rRNA	decoy
decoy_host	Cerastoderma edule	EU660759.1	18S rRNA	decoy
EOF
)

while IFS=$'\t' read -r grp org acc kind role dir; do
  [ -z "$acc" ] && continue
  base=$(basename "$dir")
  url="$dir/${base}_genomic.fna.gz"
  out="$RAW/${acc}.fna.gz"
  [ -s "$out" ] || curl -sS --retry 3 -o "$out" "$url"
  md5=$(md5sum "$out" | cut -d' ' -f1)
  echo -e "$grp\t$org\t$acc\t$kind\t$role\t$url\t$(basename $out)\t$TODAY\t$md5" >> "$MAN"
done <<< "$ASSEMBLIES"

while IFS=$'\t' read -r grp org acc kind role; do
  [ -z "$acc" ] && continue
  url="$E/efetch.fcgi?db=nuccore&id=${acc}&rettype=fasta&retmode=text"
  out="$RAW/${acc}.fasta"
  [ -s "$out" ] || { curl -sS --retry 3 -o "$out" "$url"; sleep 0.4; }
  head -1 "$out" | grep -q "^>${acc}" || { echo "BAD download $acc" >&2; exit 1; }
  md5=$(md5sum "$out" | cut -d' ' -f1)
  echo -e "$grp\t$org\t$acc\t$kind\t$role\t$url\t$(basename $out)\t$TODAY\t$md5" >> "$MAN"
done <<< "$NUCCORE"
echo done
