# Human removal vs contaminants (2026-09-30)

Is the share of reads removed as human linked to the load of contaminant or human-associated bacteria? If human
DNA came in with handling, samples with more human reads should also carry more human-skin and reagent bacteria.

## Scripts

| script | output |
|---|---|
| `scripts/01_build_tables.py` | `tables/per_sample_human_removal_and_contaminants.tsv`, `bracken_genus_bacteria_v2.tsv`, `contaminant_genus_list.tsv` |
| `scripts/02_stats.py` | `tables/stats_correlations.tsv`, `stats_group_tests.tsv`, `stats_regression.tsv`, `stats_sensitivity.tsv`, `per_genus_clr_correlations.tsv`, `human_removal_outliers.tsv` |
| `scripts/03_figures.py` | `figures/fig0` to `fig5` |
| `scripts/04_summary_figure.py` | `figures/SUMMARY_human_removal_vs_contaminants.{png,pdf}` |
| `scripts/05_key_figure.py` | `figures/KEY_human_bacteria_vs_human_removed.{png,pdf}` |

`02_stats.py` needs scipy and statsmodels (`../../config/envs/stats.requirements.txt`). The contaminant list
follows the atlas flags (Salter et al. 2014; Eisenhofer et al. 2019) plus oral genera.

## Result

From `tables/stats_correlations.tsv` (552 samples with ≥ 100 bacterial genus reads):

- The share of human-associated bacteria does not follow the share of reads removed as human
  (Spearman ρ = −0.03, p = 0.51).
- The share of reagent-list genera rises weakly with it (ρ = 0.19, p = 1e-05). After adjustment for depth,
  DNA prep, source, and tissue, this is gone (partial r = 0.02, p = 0.56).

## Status

On 2026-10-13 the sample provider confirmed 28 healthy samples without a tissue letter as foot and renamed
BNg14 to ENCE16_BNg14 (`../../01_data_preparation/manifests/sample_corrections.tsv`).

- The two per-sample tables were rebuilt with `01_build_tables.py`; only those 29 rows changed.
- `stats_*.tsv`, `per_genus_clr_correlations.tsv`, `human_removal_outliers.tsv` and `figures/` were not re-run.
  They still treat the 28 samples as tissue "none", which matters where tissue is a covariate and in the
  "native foot only" subset.
