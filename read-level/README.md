# Phase 1: read-level analysis

Microbial DNA in host whole-genome sequencing of *Cerastoderma edule* (ENA PRJEB58149, 563 runs),
analyzed at read level: every read pair is classified, with no assembly. This folder holds every step after
the CaMi pipeline run, together with the figures and the small tables behind them.

## Workflow

```
ENA PRJEB58149 (FASTQ + BAM)
  |
  |  CaMi pipeline (github.com/alihkz94/CaMi)
  |    trim (fastp) -> cockle removal (BWA-MEM2) -> human removal (minimap2) -> dedup
  |    -> Kraken 2 + Bracken, Kaiju -> cohort tables, tumor-vs-host pairs
  v
01_data_preparation     sample renames, provider metadata corrections, merge of the two result sets
02_refinement           re-trim, second host screen (host_v2), Kraken 2 confidence choice,
                        false-positive floor on pure cockle DNA
03_verification         read-level checks of named taxa, BLAST nt and Kaiju confirmation,
                        validation of the atlas calls
04_atlas                healthy-cockle atlas by tissue, genus and species tables, figures
05_early_qc_and_reports batch-confounding QC and early report figures
06_post_analysis        statistics and depth, negative controls, contamination and misassignment,
                        tumor burden, GTDB, parasites and viruses, batch strains, skin species,
                        BLAST re-check, presentation figures
```

## Running the scripts

1. Install the `cancer` conda environment (versions below), the environments in
   [`config/envs/`](config/envs/) that a folder's README names, and the databases.
2. Set the paths once in [`config/paths.env`](config/paths.env), or put overrides in
   `config/paths.local.env`.
3. Source it, then run a script or submit an `.sbatch` file:

   ```bash
   source read-level/config/paths.env
   python read-level/04_atlas/make_atlas.py
   sbatch --partition="$SLURM_PARTITION" read-level/<folder>/<script>.sbatch
   ```

Every script starts with a header that gives its purpose, inputs, outputs and how to run it. Scripts
are numbered in run order inside each folder.

### Results on group storage

The CaMi results (`results/`) were moved to group storage and renumbered on 2026-12-05. The scripts use
the original names. To run them against the share, build a symlink tree with the original names:

```bash
bash read-level/config/link_results_from_share.sh /path/to/results_links
export RESULTS_DIR=/path/to/results_links
```

| original | on the share |
|---|---|
| `01_trimmed` … `04_dedup` | `0601_trimmed` … `0604_dedup` |
| `04_refined` | `0605_refined` |
| `05_kraken2`, `06_bracken`, `07_kaiju` | `0606_kraken2`, `0607_bracken`, `0608_kaiju` |
| `08_summary`, `09_tables` | `0609_summary`, `0610_tables` |
| `10_pairs`, `11_paired_test` | `0611_pairs`, `0612_paired_test` |
| `pipeline_info*` | `0613_pipeline_info` |
| `provenance` | `0614_provenance` |

## Software and databases

These are the versions that produced most of the results. The `cancer` environment was upgraded on
2026-11-04; the analyses run after that date, and their versions, are listed in
[`06_post_analysis/README.md`](06_post_analysis/README.md). The other environments are in
[`config/envs/`](config/envs/).

| tool | version |
|---|---|
| CaMi | in-house pipeline `cockle-microbiome` 3.x, the code base released as [CaMi](https://github.com/alihkz94/CaMi) 1.x |
| fastp | 1.3.6 |
| BWA-MEM2 | 2.3 |
| minimap2 | 2.31 |
| samtools | 1.24 |
| Kraken 2 | 2.17.1 |
| Bracken | 3.1 |
| Kaiju | 1.10.2 |
| BLAST+ | 2.17.0 |
| SeqKit | 2.13.0 |
| MEGAHIT | 1.2.9 (MAG and virus checks in `06_post_analysis/C_contam_misassign`, `F_parasite_viral`) |
| skani | 0.4.0 |
| Python, `cancer` env | 3.12.13 (pandas 3.0.6, NumPy 2.5.3, matplotlib 3.11.2; no SciPy) |
| Python, atlas env | 3.12.14 (pandas 3.0.6, NumPy 2.5.3, SciPy 1.18.1, matplotlib 3.11.2; `config/envs/atlas.explicit.txt`) |
| Python, stats env | SciPy 1.18.0, statsmodels 0.14.6 (`config/envs/stats.requirements.txt`) |

| database | version |
|---|---|
| Kraken 2 standard-16 | 2 April 2025 (`standard_16gb_20250402`) |
| Kaiju nr_euk | index of May 2023 |
| BLAST nt | downloaded April 2025 |
| GTDB | release 226 (Kraken 2 index `k2_gtdb_r226_20250609`) |
| Host references | *C. edule* V1.2; xbCerEdul1.1 primary (GCA_963989375.1) and alternate (GCA_963989325.1); human GRCh38 |

## What is not included

Reads, alignments, Kraken and Kaiju per-read outputs, logs and work folders. These are large and can be
rebuilt from ENA with CaMi and the scripts here. Tables over 5 MB are left out and named in the README of
their folder. The assembly pilot that selected the phase-2 samples belongs to phase 2.
