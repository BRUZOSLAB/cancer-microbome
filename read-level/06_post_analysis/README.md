# Post analysis (2026-10-16 to 2026-11)

Analyses run on the CaMi results ([alihkz94/CaMi](https://github.com/alihkz94/CaMi)), the refined reads
(`../02_refinement/`) and the healthy-tissue atlas (`../04_atlas/`). Each folder is one question.

First-level analyses use **all 563 samples and all 38 tumor/host pairs**; tissue, DNA prep (native or
whole-genome amplified, WGA), country, disease status and pair tier are columns, and the stricter pair sets
(tiers 1–3: 22 pairs, tiers 1–2: 17, tier 1: 9) are sensitivity rows.

| folder | question |
|---|---|
| [`A_stats_depth/`](A_stats_depth/) | sequencing depth, site clustering, the paired test on all 38 pairs, power |
| [`B_negative_controls/`](B_negative_controls/) | false detections from pure cockle DNA under the atlas rule; Kaiju's floor |
| [`C_contam_misassign/`](C_contam_misassign/) | contamination checks for human-associated genera; misassignment of *Leclercia* and *Renibacterium*; MAGs |
| [`D_tumour_burden/`](D_tumour_burden/) | cancer-cell fraction of every tumor and host-tissue sample |
| [`E_gtdb/`](E_gtdb/) | microbial reads Kraken 2 standard-16 misses, rescued with GTDB r226; GTDB names of the atlas genera |
| [`F_parasite_viral/`](F_parasite_viral/) | read-level screen for bivalve parasites and viruses; viral fraction |
| [`G_headline_figures/`](G_headline_figures/) | atlas genus figures with the contamination-flagged genera removed (sensitivity) |
| [`H_talk/`](H_talk/) | presentation figures and the checks behind them: contamination status, run or place, library totals, figure audit |
| [`I_batch_strain/`](I_batch_strain/) | strain test: the batch-lane *Brevundimonas* and *Agrobacterium* are one strain each |
| [`J_skin_species/`](J_skin_species/) | species of *Cutibacterium* and *Staphylococcus* in healthy foot |
| [`K_blastn_task/`](K_blastn_task/) | `blastn -task blastn` re-check of six genera megablast never confirmed |
| [`report_checks/`](report_checks/) | full-precision recomputation of report Tables 3 and 10 |

Folder names keep the original spelling (`D_tumour_burden`) because the scripts refer to them. Task labels
in script names and comments (T1–T12) number the questions of the analysis plan.

## Running

```bash
source read-level/config/paths.env
```

The scripts read inputs under `$COCKLE_ROOT` and write into `$COCKLE_ROOT/analysis_20261016/<folder>/`, the
folder layout they were run in. Several find their neighbors relative to their own location and the sbatch
wrappers `cd` into that folder, so deploy the scripts there and run them from it (each script's header gives
its Run line):

```bash
F=A_stats_depth
rsync -a --include='*/' --include='*.py' --include='*.sh' --include='*.sbatch' --include='*.txt' \
    --include='lists/***' --exclude='*' \
    "read-level/06_post_analysis/$F/" "$COCKLE_ROOT/analysis_20261016/$F/"
```

This also copies the sample and reference lists the scripts read (`lists/`, `samples.txt`, `refs*.txt`). The
mapping jobs of I and J run in a staged copy under `$SCRATCH_DIR`; their READMEs list what to stage.

**Versions.** Folders A–G ran in the `cancer` environment with the versions in `../README.md`. The environment
was upgraded on 2026-11-04; everything run after that date used Python 3.12.16, pandas 3.1.0, NumPy 2.5.4,
samtools 1.25, Kraken 2 2.17.2, Kaiju 1.10.3, fastp 1.4.0 and SeqKit 2.14.0 (minimap2, BLAST+ and matplotlib
unchanged). That covers I, J, K, `report_checks`, the H_talk outputs from 2026-11-04 on, and
`A_stats_depth/prevalence_sensitivity/` and `paired_all_tiers/prep_groups_bracken_genus.tsv`. The environment
had no SciPy at the time, so statistics are written in NumPy. The exception is `H_talk/sick_tissue_checks.py`,
which imports SciPy; it looks like it ran with the system Python 3.11.2 (SciPy 1.10.1), the version
`report_checks` compares against. Jobs ran on the `slurm` partition, mostly on node slurm-406, which holds the
data.

Large intermediate files (per-sample count tables over 5 MB, read sets, BAM slices, assemblies, logs) are not
in the repository; the scripts rebuild them.
