# C. Contamination (T4) and misassignment (T5) checks

All 563 samples. Tissue, DNA prep, country, disease and pair tier are columns of `tables/samples_all.tsv`.

## What was done

1. **Counts** (`01_build_counts.py`): genus counts and atlas-rule detections for all 563 samples, with the
   atlas's own code (`04_atlas/make_atlas.py`, read-only). On the 462 healthy samples it reproduces
   `atlas_genus.tsv` exactly (`tables/check_atlas_reproduced.txt`). Its main output, `tables/genus_counts_long.tsv` (64 MB), is
   not in the repository; later folders read it, so run this script first.
2. **Pattern and decontam** (`03_patterns_decontam.py`, `stats_np.py`): 40 human-associated genera plus marine
   and run-contaminant controls. Prevalence by group, prep, disease, country and flowcell with Wilson
   intervals; dilution (Spearman ρ of relative abundance against microbial load); decontam's frequency method
   reimplemented in numpy.
3. **Read level** (`04a_make_tasks.py`, `04b_readlevel.sbatch`, `05_readlevel_summary.py`, `clade_reads.py`):
   57 sample × genus read sets (≤ 50,000 pairs each) from the per-read Kraken 2 calls, aligned with minimap2 to
   44 RefSeq genomes (`refs/references.tsv`, fetched by `02_fetch_refs.sh`). Identity, aligned fraction,
   coverage breadth and evenness, rRNA and housekeeping-gene enrichment.
4. ***Renibacterium* msa/p57** (`06a`–`06c`): expected against observed reads of the *R. salmoninarum*
   virulence gene, by arithmetic, by mapping coverage and by tblastn with 7 housekeeping proteins as controls.
5. **Verdicts and sensitivity** (`07_flag_atlas.py`, `sensitivity.py`, `08_t5_figures.py`; `09_summaries.py`
   runs them in order): `atlas_genus_flagged.tsv` adds `contamination_risk`, `contamination_verdict` and
   `contamination_evidence` to the atlas.
6. **MAGs** (`m0`–`m5`): per group, the reads Kraken 2 placed in the genus plus a seeded margin of
   unclassified pairs; MEGAHIT 1.2.9 (contigs ≥ 1 kb); binning by read label and coverage (no binner was
   installed); about 60 marker proteins by tblastn and 16S/23S by blastn; naming with skani 0.4.0 against a
   sketch of 6,072 GTDB r226 species representatives. Species names only at ANI ≥ 95%, ≥ 50% aligned and a
   bin ≥ 1 Mb. `mags/stress_test/` checks the purity of three bins and reassembles the *Renibacterium*
   samples without any Kraken 2 selection.

`run_remote.sh`, `04c_readlevel_staged.sh`, `06b_msa_staged.sh` and `06b_remote_inner.sh` ran steps on other
slurm nodes while slurm-406 was full, by streaming the inputs into node-local scratch.

## Results

- **Contamination risk** (`atlas_genus_flagged.tsv`, 433 atlas rows): 23 high, 87 moderate, 320 low,
  3 not assessed.
  - High: *Cutibacterium* (*C. acnes*, 100% identity, near-uniform coverage), *Staphylococcus* (98–100% to
    *S. epidermidis*, *S. warneri*, *S. capitis*), and a human-gut cluster on flowcell HYG73DSXX
    (*Bacteroides*, *Faecalibacterium*, *Phocaeicola*, *Alistipes* and others) that decontam also calls. The
    skin genera fall with microbial load (ρ −0.48 and −0.60; marine controls −0.04 to −0.32) and with depth
    (`../A_stats_depth/T1_depth/named_movers.tsv`).
  - Moderate: *Corynebacterium*, *Streptococcus* (human oral species in tumor and WGA libraries),
    *Micrococcus*, *Kocuria*, *Enterococcus* and other rare human genera. Pure cockle DNA gives none of these
    (`../B_negative_controls/tables/named_genera.tsv`).
- **Sensitivity** (`tables/sensitivity_summary.md`): removing the high-risk genera, or all 34 high- and
  moderate-risk human-associated genera, changes no other taxon's class in any tissue; foot prevalences of the
  rest rise by at most 1.1 points.
- **Misassignment (T5).** Neither taxon is a lowest-common-ancestor misassignment of a related genus.
  - *Leclercia*: 90% of mates at 99.3% identity to *L. adecarboxylata*, genome-wide coverage. Reported at genus
    rank, origin unresolved.
  - *Renibacterium*: 96% of mates at 96.7% to *R. salmoninarum*; msa/p57 absent in all 9 samples (sample
    ENCE17_3569F: 0 reads observed against 25 expected from its coverage). A relative, not the fish pathogen.
  - Positive control *Endozoicomonas*: a genus with no sequenced species gives the same pattern.
- **MAGs** (`mags/mag_summary.tsv`):

| group | bin | closest | name |
|---|---|---|---|
| *Renibacterium* (6 foot samples) | 2.65 Mb, N50 14.5 kb, 52/56 markers | *R. salmoninarum* 94.4% ANI, 87% aligned | *Renibacterium* sp. |
| *Leclercia* | 1.55 Mb, fragmentary | *L. adecarboxylata* 98.5%, 89% aligned | *Leclercia* (genus) |
| *Endozoicomonas*, ENCE17_4511M-wga | 4.1 Mb, 57/59 markers | *E. elysicola* 86.1% | *Endozoicomonas* sp. |
| *Endozoicomonas*, native foot | 0.18 Mb | about 96% to *E. atrinae* | *Endozoicomonas* sp. |
| *Psychrobacter* | 4.7 Mb, strain mix | 96.2%, 42% aligned | *Psychrobacter* sp. |
| *Acinetobacter*, *Stenotrophomonas* | ≤ 22 kb | – | not resolved |

Caveats: no CheckM (marker counts stand in for completeness); the *Renibacterium* bin's rRNA fragments are
only 88–90% similar to *R. salmoninarum*; the *Leclercia* bin is about 30% of a genome. decontam had low power:
with the load proxy it calls the gut cluster but not the skin genera or the batch contaminants.

Not in the repository: the read-to-contig maps of the MAG checks (`mags/*/map.tsv`, 44–125 MB each, written by
`scripts/m2_assemble.sbatch`), and the working reports that the evidence column of `atlas_genus_flagged.tsv`
cites (`misassignment_report.md`); their results are summarized above.
