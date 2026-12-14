# 02 Refinement

The first pipeline run (CaMi steps 01–08) left two kinds of non-microbial reads in the "microbial"
read set: adapter dimers, because fastp was not given the adapter, and cockle reads that missed the
single V1.2 reference. Both were classified as bacteria. This step re-filters the non-host reads from
run 1 (`results/04_dedup`) and classifies them again. **All microbial results from here on use the
refined reads** (`results/04_refined` onward).

## Steps

| script | what it does |
|---|---|
| `01_build_host_v2.sbatch` | Builds `host_v2`: *C. edule* V1.2 plus xbCerEdul1.1 primary (GCA_963989375.1) and alternate haplotype (GCA_963989325.1). Before indexing, 5 kb windows are classified with Kraken 2 (confidence 0.5), and windows assigned to Bacteria, Archaea or Viruses are masked |
| `stage_to_node.sh` | Copies one shard of samples to a compute node's local disk |
| `02_refine.sbatch` | Per sample: fastp with the TruSeq adapters, `--trim_poly_g`, `--length_required 50`, `--low_complexity_filter`; minimap2 against `host_v2` with the pipeline's host rule (CaMi `bin/keep_nonhost.sh`: coverage ≥ 0.50, divergence ≤ 0.10); then Kraken 2 + Bracken |
| `03_kaiju.sbatch` | Kaiju nr_euk on the refined reads, one index load per batch (`kaiju-multi`) |
| `04_choose_confidence.py` | Compares Kraken 2 confidence 0, 0.05, 0.1 and 0.2 and writes `confidence_choice/` |
| `05_collect_refine_stats.py` | Combines the per-sample refine counts into `refine_stats.tsv` |

Run order: `01` once; then for each node `stage_to_node.sh`, `02` with `MODE=multi` (confidence sweep),
and `03`. After `04` picks the confidence, run `02` again with `MODE=full` at that value; the refined
reads are reused. The jobs ran on slurm-102 to slurm-105, and every file was checked against its
node checksum when it was copied back.

## Results

**host_v2** (`host_v2/SUMMARY.txt`): 5,049 sequences, 2.45 Gb. Of 492,667 windows, 22 were classified
and none fell in Bacteria, Archaea or Viruses, so no window was masked (`masked_windows.tsv` holds
only its header line; `windows.report` is the Kraken 2 report).

**Read pairs** (`refine_stats.tsv`, 563 samples):

| | read pairs |
|---|---|
| entering (run-1 non-host, deduplicated) | 3,517,165,026 |
| after fastp | 3,497,381,400 (0.6% removed) |
| after the host_v2 screen | 1,437,887,337 (58.9% of the remainder removed as cockle) |

The median sample keeps 20.4% of its pairs (range 13.5–99.1%).

**Kraken 2 confidence** (`confidence_choice/summary.tsv`):

| confidence | median microbial genus reads | median genera detected | Spearman ρ, genera vs depth |
|---|---|---|---|
| 0 | 5,258 | 35 | 0.24 |
| **0.05** | 2,240 | 13 | 0.54 |
| 0.1 | 1,323 | 9 | 0.67 |
| 0.2 | 197 | 3 | 0.85 |

**0.05 was chosen** (`confidence_choice/CHOSEN_CONFIDENCE`). Per genus, `markers.tsv` shows how
adapter-dimer and cockle artifact genera (*Xanthomonas*, *Mycobacterium*, *Buchnera*, …) and validated
marine genera (*Vibrio*, *Endozoicomonas*, …) respond to each confidence.

**False-positive floor** (`false_positive_floor/summary.tsv`): about 2 million error-free read-length
fragments of the cockle genome were classified, so every bacterial call is a false positive. With
standard-16 at confidence 0.05, 0.0053% of fragments were called bacterial (0.0101% at confidence 0,
0.0009% at 0.1). Fragments without sequencing errors match more easily than real reads, so these
rates are upper bounds. The script is CaMi `scripts/calibration/10_false_positive_floor.sbatch`.

## Versions

fastp 1.3.6, minimap2 2.31, samtools 1.24, SeqKit 2.13.0, Kraken 2 2.17.1 with standard-16 of
2 April 2025, Bracken 3.1, Kaiju 1.10.2 with nr_euk.
