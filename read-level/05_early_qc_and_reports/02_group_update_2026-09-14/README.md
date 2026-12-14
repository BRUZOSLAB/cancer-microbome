# Group update figures (2026-09-14)

Three figures of the paired tumor vs host test at species level (Kaiju), made for a group update. They use the
first CaMi results (run 1, before refinement) and CaMi's own sign-flip test (`bin/_stats_common.py` in
[CaMi](https://github.com/alihkz94/CaMi)). The script first recomputes the published q-values of
`results/11_paired_test/paired_results_kaiju_species.tsv` (largest difference 1.1e-16) and then draws them.

| file | content |
|---|---|
| `make_figures.py` | makes everything below |
| `figA_result_overview.{png,svg}` | all species tested and the species that differ |
| `figB_example_species.{png,svg}` | per-cockle values of six example species |
| `figC_how_solid.{png,svg}` | leave-one-pair-out stability and split halves |
| `data_all_species.csv`, `data_six_examples_per_cockle.csv` | the numbers behind the figures |
| `results_summary.json` | summary counts |

Run-1 result: 17 pairs (tiers 1-2), 2,930 species tested, 56 with q < 0.05 (36 lower and 20 higher in the
tumor); 19 of the 56 stayed below q < 0.05 in all 17 leave-one-pair-out runs.

These numbers predate the refinement (`../../02_refinement/`), the triple confirmation
(`../../03_verification/`) and the batch findings (`../01_batch_confounding/`). Do not cite them as results.
