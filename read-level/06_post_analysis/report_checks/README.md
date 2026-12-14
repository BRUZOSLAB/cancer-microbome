# Report checks

`table3_rho_precision.py` recomputes, at full precision, the dilution correlation (Spearman ρ on samples with
≥ 5 reads) and the 2.5% quantile of its shuffled null for the genera of Table 3 of the phase-1 report, with the
same rule and seeds as `../H_talk/make_fig_foot_status.py`. It also recomputes the six Fisher tests of Table 10
with NumPy and shows they match SciPy. Output: `table3_rho_precision.tsv`.

Run inside `$COCKLE_ROOT/analysis_20261016/report_checks` with the genus names as one comma-separated argument.
It reads `../H_talk/library_totals.tsv`, `../H_talk/contamination_categories.tsv` and
`../C_contam_misassign/tables/{genus_counts_long,samples_all}.tsv`.
