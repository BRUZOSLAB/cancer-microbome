# Early QC and reports

Checks and report figures made while the CaMi pipeline ([alihkz94/CaMi](https://github.com/alihkz94/CaMi))
was producing its first results. They are kept as the record of how the later design came about. Two of them
predate the refinement in `../02_refinement/` and the sample corrections of 2026-10-13. Later analyses
supersede their numbers.

| folder | date | uses | status |
|---|---|---|---|
| [`01_batch_confounding/`](01_batch_confounding/) | 2026-08-28 to 08-31 | CaMi run 1 | superseded by the batch checks in `../03_verification/02_verification_v2/batch/` and `../06_post_analysis/` |
| [`02_group_update_2026-09-14/`](02_group_update_2026-09-14/) | 2026-09-14 | CaMi run 1, paired test | superseded by the paired analysis on refined reads in `../06_post_analysis/` |
| [`03_human_removal_vs_contaminants/`](03_human_removal_vs_contaminants/) | 2026-09-30 | refined reads | statistics and figures predate the 2026-10-13 tissue corrections (see its README) |

All scripts read `config/paths.env`; source it first. The scripts write next to their original locations
(`$WORK_ROOT/microbiome_qc`, `$COCKLE_ROOT/human_removal_vs_contaminants`, or the script's folder).
