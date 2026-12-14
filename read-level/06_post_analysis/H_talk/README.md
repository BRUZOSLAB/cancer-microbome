# H. Presentation figures and the checks behind them

Figures for the phase-1 results presentation (October–November 2026), and the analyses made for them. Every
figure is drawn from tables built earlier in `06_post_analysis` and in the atlas (`../../04_atlas`), and every
plotted number is also written to a `.tsv` next to the figure.

## Figures (`figures/`)

| figure | script | content |
|---|---|---|
| `sample_flow_slide` | `make_fig_sample_flow.py` | sample composition: animal status, sample type, handling and library prep, and the use of each set |
| `foot_status_slide`, `foot_claims_slide` | `make_fig_foot_status.py`, `make_fig_foot_claims.py` | healthy-foot prevalence of each genus with its evidence (BLAST, reagent list, run dependence, dilution, human strain, collection batch) and the resulting status |
| `bubble_country_status`, `bubble_tissue_status` | `make_fig_bubble_status.py` | atlas bubble maps (genus × country for foot, genus × tissue) with one status per genus |
| `bubble_mantle_country` | `make_fig_mantle_country.py` | healthy mantle (17 samples) by country |
| `bubble_hemolymph` | `make_fig_hemolymph.py` | healthy hemolymph (6 WGA samples): genera in ≥ 3 samples and their BLAST confirmation |
| `dilution_slide` | `make_fig_dilution_slide.py` | genus share against microbial load in healthy foot, with a low-count null (`dilution_low_count_check.tsv`) |
| `batch_signal_slide` | `make_fig_batch_signal.py` | genera that follow the collection period on the five flowcells that carry both periods |
| `strain_clone_slide` | `make_fig_strain_slide.py` | consensus differences between countries for the same lineage (`strain_test/`) |
| `host_noise_slide` | `make_fig_host_noise.py` | false microbial calls on pure cockle DNA for Kraken 2, Kaiju and GTDB (`../B_negative_controls`) |
| `renibacterium_bin_gc_depth` | `make_fig_renibacterium_bin.py` | GC and depth of the classifier-free assembly of the six *Renibacterium* samples (`../C_contam_misassign/mags`) |
| `tissue_vs_cancer_detection`, `tissue_vs_cancer_spain` | `make_fig_tissue_vs_cancer.py`, `make_fig_tissue_spain.py` | detection of the three genera lower in tumors in the paired test, by group, all countries and Spain only |
| `fig_skin_species` | `make_fig_skin_species.py` | Bracken species behind the four human-skin genera in the 38 tumor/host pairs |

Figure text uses US spelling (`regen_us_spelling.sbatch`); file names and data keys keep the original spelling.

## Checks and tables

- **Contamination status per foot genus** (`contamination_categories.tsv`, 320 genera; rules in
  `make_fig_foot_status.py`): unconfirmed 184, origin open 77, no contamination flag 35, looks like
  contamination 16, follows collection batch 8.
- **Run or place** (`origin_tests.py` → `origin_tests.tsv`, `origin_module.tsv`, `origin_era.tsv`,
  `origin_fine_site.tsv`, `origin_membership.tsv`, `origin_neighbours.tsv`): for the common foot genera, whether
  detection follows the flowcell within a site-year or the site-year within a flowcell (label permutations;
  rules fixed before the run).
- **True library totals** (`origin_checks2.py` → `library_totals.tsv`): for the 66 libraries obtained as BAM
  files, `raw_pairs` counts only the unmapped reads, so per-pair rates use the totals from the BAM index
  statistics (`total_pairs`, `load_true`) instead.
- **Paired-result framing** (`quick_checks.py` → `check1_haemolymph_matched.tsv`, `check2_dose_response.tsv`):
  healthy vs tumor WGA hemolymph, and genus share against the cancer-cell fraction (`../D_tumour_burden`).
- **Solid tissue of tumor-bearing animals** (`sick_tissue_checks.py` → `sick_tissue_check{3,4,5}_*.tsv`).
- **Reagent-list genera with marine records** (`acinetobacter_check.py`).
- **Number audit** (`audit_numbers.py` → `check_genus_by_group.tsv`, `check_genus_by_group_v5.tsv`): every
  number quoted in the presentation recomputed from the source tables.
- **Figure audit** (`audit_figures/`): independent recomputation of the figures (`figure_audit.py`,
  `audit2.py`, `verify_*.py`; the last uses the standard library only), and a species check of the top foot
  genera by competitive mapping (`species_check*.sbatch`, `species_pick.py`, `species_summary.py`).
  `verify_final.txt` is the output of that audit run (31 October 2026); the status counts in it predate the
  final categories above.
- **Strain comparison between countries** (`strain_test/`): reads mapped competitively to the references in
  `refs*.txt`, consensus distances per pair of country pools (`strain_distance*.tsv`, `strain_share.tsv`).

## Running

Scripts use paths relative to this folder inside `$COCKLE_ROOT/analysis_20261016/H_talk`; deploy them as
described in `../README.md`, then run the Slurm wrappers (`run_*.sbatch`, `regen_*.sbatch`, and the wrappers
next to each check). The large inputs they read (for example
`../C_contam_misassign/tables/genus_counts_long.tsv`) are rebuilt by the scripts of the earlier folders. Logs,
mapping intermediates (`audit_figures/species/`) and working notes are not included.
