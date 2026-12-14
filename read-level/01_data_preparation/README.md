# 01 Data preparation

Sample manifests, one-off fixes to the input data, and the record of three changes to the result tree:
the metadata update of 2026-10-13, the merge of the two result sets, and the move to group storage.
Downloading the 563 runs and running the pipeline are done by
[CaMi](https://github.com/alihkz94/CaMi) (`scripts/download/`, `main.nf`); they are not repeated here.

## Manifests

| file | content |
|---|---|
| `manifests/ena_metadata.tsv` | One row per sample (563): ENA accessions, disease status, tissue, site, country, year, WGA status. Built by CaMi `scripts/download/build_ena_metadata.py`, with the corrections below applied |
| `manifests/sample_corrections.tsv` | Facts from the sample provider that the ENA workbook and the sample codes lack: 28 healthy samples are foot; `BNg14` is `ENCE16_BNg14` (Noia, Spain, 2016) |
| `manifests/download_list.tsv`, `sample_name_map.csv` | ENA FASTQ downloads (498 runs) and the accession-to-sample-code map of the 497 samples that use them |
| `manifests/skipped_bam_only.tsv` | The 66 samples whose reads were extracted from the ENA BAM: 65 runs published only as BAM, and ERR10694395 |
| `manifests/flowcell_map.tsv` | Flowcell and lane per sample, from the read headers (`02_derive_flowcells.sbatch`) |
| `manifests/pairs_flowcell.tsv` | Flowcells of the tumor and host sample of each of the 38 pairs |

## Scripts

| script | what it does |
|---|---|
| `01_fetch_ERR10694395.sbatch` | First extraction of ERR10694395 (PACE17_427F) from its BAM, because its ENA FASTQ mates are out of step by one record. The run was then added to `skipped_bam_only.tsv`, so the final reads come from the regular BAM route. 497 FASTQ + 66 BAM = 563 samples |
| `02_derive_flowcells.sbatch` + `derive_flowcells.sh` | Reads the first 200,000 read names of each sample and tabulates flowcell and lane; ENA does not carry them |

### `metadata_update_20261013/`

Applies the provider corrections of 2026-10-13: 28 healthy samples set to foot (healthy foot becomes
438) and `BNg14` renamed `ENCE16_BNg14`. Detection counts do not change; only 29 metadata rows do.

| file | what it does |
|---|---|
| `edit_keys.py` | Renames the sample key in data tables (whole token only), keeping a backup of each file |
| `compare_tables.py` | Compares the regenerated cohort tables with the previous ones |
| `audit.py` | Independent audit: 18 checks re-derived from the files, all PASS on 2026-10-13 |
| `renames.tsv` | Every renamed file: old path, new path, size |

### `results_merge_20261013/`

The refined results (`results_v2`: re-trim, second host screen, Kraken 2 confidence 0.05, see
[`../02_refinement/`](../02_refinement/)) were merged into `results/`, and the run-1 read files they
replaced were deleted (3,344 files, 6.8 TB; they can be rebuilt from the raw reads).

| file | what it checks |
|---|---|
| `check.sbatch`, `compare.py` | Cohort tables rebuilt from the merged folder match `results/09_tables`: values identical; the four wide tables differ only in column order and `aggregate_report.txt` only in the order of two tied lines |
| `md5check.sbatch` | The 19,155 node checksums verify at their new paths, except `confidence_choice/{markers,summary}.tsv` (recomputed after the node checksum was taken) and three self-referencing `MD5SUMS.part` lines |
| `hr.sbatch` | The human-removal tables rebuild from the merged folder: two identical, the third differs only in 11 log10 values at about 1e-15 |
| `delete.sbatch` | Deletes the superseded run-1 reads after listing every path and size (destructive; record only) |

### `move_results_to_share_20261205/`

`copy_verify.sbatch` copies `results/` to group storage, renumbered in pipeline order (`0601_trimmed`
… `0614_provenance`, map in [`../README.md`](../README.md#results-on-group-storage)). It then checks every
file by md5, reading it back from the share with O_DIRECT. The local copy was removed only after all
files verified.
