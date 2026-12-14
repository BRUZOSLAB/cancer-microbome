# Paired tumour vs matched-host test: all 38 pairs (first level) and sensitivity rows

Script: `scripts/03_paired.py` (numpy reimplementation of `cockle-microbiome/bin/paired_test.py` +
`_stats_common.py`). Input: `results/09_tables/counts_long.parquet` (Homo removed), `results/10_pairs/pairs.tsv`.
Method unchanged: prevalence filter (non-zero in >= 50% of the tested samples) before CLR, pseudocount 0.5,
CLR, tumour minus host, two-sided sign-flip test on |sum d|; exact enumeration (p = b/m) for n <= 20,
seeded Monte Carlo above (200,000 draws, seed 11, Phipson-Smyth p = (b+1)/(m+1), floor 5.0e-6);
BH across taxa; Wilcoxon signed-rank (exact when no ties) as a cross-check.

## Reproduction check (before trusting anything else)

The n = 17 row (tiers 1-2) reproduces `results/11_paired_test` for all four method/rank combinations:
same taxa (13, 3, 121, 2,730), same q < 0.05 counts (8, 0, 4, 53), max |difference| in p and q <= 2.2e-16,
Wilcoxon p identical, `n_tumour_higher` identical (`reproduction_check_n17.tsv`).

## Design rows (Bracken genus, the headline table)

| design | pairs | taxa tested | q < 0.05 | taxa with q < 0.05 |
|---|---|---|---|---|
| **all 38 (first level), pooled** | 38 | 15 | 7 | Psychrobacter, Acinetobacter, Stenotrophomonas (lower in tumour); Staphylococcus, Cutibacterium, Corynebacterium, Streptococcus (higher) |
| all 38, tier as stratum | 38 | 15 | 7 | same 7 |
| tiers 1-3 | 22 | 15 | 7 | Acinetobacter, Psychrobacter, Stenotrophomonas, Endozoicomonas (lower); Cutibacterium, Corynebacterium, Staphylococcus (higher) |
| tiers 1-2 | 17 | 13 | 8 | Acinetobacter, Psychrobacter, Pseudomonas, Stenotrophomonas, Endozoicomonas (lower); Staphylococcus, Cutibacterium, Corynebacterium (higher) |
| tier 1 | 9 | 13 | 0 | none; smallest p = 0.0117, exact floor 2/2^9 = 0.0039, so BH across 13 taxa cannot reach 0.05 |

Tier as a stratum: statistic T = sum over tiers of sqrt(n_s) * S_s / sqrt(sum d_i^2 in s). Each tier is
scaled by its own permutation SD, so the noisy WGA tiers cannot dominate by variance alone. The sign-flip
null is unchanged, and the pooled and stratified p use the same Monte Carlo draws.

Six genera reach q < 0.05 at n = 17, n = 22 and n = 38: Acinetobacter, Psychrobacter, Stenotrophomonas,
Staphylococcus, Cutibacterium and Corynebacterium. In all three rows they point the same way: the tumour
(haemolymph) side has less of the three environmental Gammaproteobacteria and more of the three
human-skin-associated genera. Streptococcus is the only genus that the 38 pairs add, and its sign does
not follow prep in tier 4. Two n = 17 hits are lost at n = 38:
- Pseudomonas: in tier 4 its sign follows prep, and in tier 3 it is positive.
- Endozoicomonas: with 76 samples it falls below the 50% prevalence filter, so it is not tested.

Other ranks (`summary_by_design.tsv`): kaiju phylum q < 0.05 in 38 / 10 / 4 / 0 taxa (n = 38/22/17/9);
kaiju species 736 / 214 / 53 / 0; Bracken species 0 in every row. 540 of the 736 kaiju-species hits at
n = 38 appear only at n = 38. They should be read in the light of the tier-4 diagnostic below, not as new
disease signal.

## Tier-4 prep diagnostic (`tier4_prep_diagnostic_*.tsv`)

Tier 4 has 16 pairs: 9 with the tumour WGA and the host native, and 7 with the tumour native and the host WGA.
If the disease (or tissue) drives a taxon, the tumour-minus-host difference keeps its sign in both subgroups.
If the prep drives it, the sign flips with whichever side was amplified. For each taxon we report:
- the two subgroup means;
- a balanced disease component, (m1 + m2)/2;
- a prep component, (m1 - m2)/2 (WGA minus native);
- an exact two-sample permutation p for the split (C(16,7) = 11,440 splits; BH across taxa).

Bracken genus (15 taxa):
- **10 of 15 genera change sign with the prep.** For 7 the split is significant (q < 0.05):
  - Vibrio, Shewanella, Polaribacter and Tenacibaculum: higher on whichever side was WGA, by about 2-3
    CLR units.
  - Pseudomonas, Corynebacterium and Cutibacterium: higher on the native side.
- 5 genera have the same sign in both directions, consistent with disease/tissue: Acinetobacter,
  Psychrobacter, Staphylococcus, Streptococcus and Sulfitobacter.
- Across taxa, the balanced disease component correlates with the tiers 1-2 effect (Spearman 0.72).
  The prep component does not (-0.25).

Kaiju species: 1,599 of 2,739 tested species change sign with the prep in tier 4, and 734 have a
prep split with q < 0.05.

**Caveats, stated plainly**
1. Tier 4 (16 of 38 pairs) is disease confounded with library prep. Its pooled tumour-minus-host
   difference cannot be read as a disease effect. For about two thirds of the genera, the direction
   within tier 4 is set by which side was amplified.
2. Tier 3 (5 pairs) has no prep difference inside the pair, but WGA distorts abundance on both sides.
3. Every tier compares haemolymph with foot, mantle or adductor. Each pair is a tissue contrast as
   much as a disease contrast, and pairing cannot remove that.
4. Adding tiers 3-4 raises the paired-difference SD: the median per-genus SD is 2.25 at n = 17 and 3.38
   at n = 38. Most of the extra power from n = 38 is therefore lost to noise (see T7).
5. At n = 38 the genus results agree with n = 17 because the six robust genera are robust, not because
   tier 4 is clean. Read the all-38 table with its tier columns (`tier{1..4}_mean_diff`,
   `tier{t}_p_exact`) and the sensitivity rows beside it.
6. Prevalence filtering is redone in each row, so the set of tested taxa differs between rows
   (Endozoicomonas is in the n = 17 and n = 22 rows but not in the n = 38 row).

Files: `pairs_with_caveats.tsv` (38 pairs with tier, prep, mismatch flag, N of both members, caveat text),
`paired_results_<method>_<rank>.tsv` (all design rows stacked; `design` column), `clr_matrix_all38_*.tsv`,
`summary_by_design.tsv`, `reproduction_check_n17.tsv`, `tier4_prep_diagnostic_*.tsv`.
