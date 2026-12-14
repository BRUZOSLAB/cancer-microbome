# T1: are the atlas prevalence rankings stable at matched depth?

**Definitions.**
- N = genus-resolved microbial reads: Kraken2, confidence 0.05, genus clade counts with Arcobacteraceae
  merged and Homo excluded. This reproduces `atlas/tables/samples.tsv` exactly for all 462 healthy
  samples, and the merged N reproduces `genus_microbial_reads_merged` exactly.
- Rarefaction: multivariate hypergeometric subsampling, 500 iterations, seed 20261016.
- Detection rule after rarefaction: >= 10 reads AND >= 1% of the target N.
- Rule A (primary): Kraken2 counts with Kraken2's own rule.
- Rule B (secondary): v5 merged Kraken2 + Kaiju counts with the merged rule.
- The published v5 detection is a union that also includes Kaiju's own-count rule. That part cannot be
  rarefied on the same read vector, so neither A nor B is exactly the published rule.

**Targets.**
- Lower decile of all 563 samples: N = 295. At this N the 10-read clause binds, so the effective
  threshold is 3.4%.
- Lower quartile: N = 669.
- N = 1,000: the point where both clauses equal 1%.
- Rule B lower decile: N_merged = 2,072.

Samples below the target are dropped from the matched-depth version only:

| target N | healthy foot dropped (of 438) | all samples dropped (of 563) |
|---|---|---|
| 295 | 51 | 56 |
| 669 | 127 | 140 |
| 1,000 | 177 | 194 |

Other groups dropped at N = 295: 1 of 26 native tumour haemolymph, 4 of 35 WGA tumour haemolymph, and no
mantle or host-tissue samples (`depth_distribution.tsv`).

**Statement: the top of the ranking is stable. The bottom and a few named taxa are depth-sensitive.**

Healthy foot:
- At N = 295, Spearman between full-depth and matched-depth prevalence is 0.85 (Kendall 0.72) over 190
  genera, and 9 of the top 10 genera are shared. Vibrio, Pseudomonas, Acinetobacter, Stenotrophomonas
  and Cutibacterium stay in the top 5, with only Vibrio and Pseudomonas swapping places.
- Absolute prevalence falls everywhere at N = 295 because the threshold rises to 3.4% (Vibrio
  0.67 -> 0.54). Genera with >= 5% prevalence drop from 32 to 22.
- At N = 669 and N = 1,000, rarefying the retained samples hardly changes the ranking (Spearman 0.97;
  9-10 of the top 10 shared).
- What does change the ranking is **which samples are deep enough**. Against the full-depth atlas on
  all 438 samples, Spearman is 0.79 at N = 1,000.

Mantle (n = 17) is stable: Spearman 0.85-0.97. Healthy WGA haemolymph (n = 6) is not stable at N = 295
(Spearman 0.44), but is at N = 669 (0.72) and under rule B (0.93). Rule B is stable throughout
(0.86-0.95).

**Named taxa that move**, foot (`named_movers.tsv`):
- **Cutibacterium** and **Staphylococcus** are depth-associated, not rarefaction-sensitive.

  | genus | full depth, all foot | full depth, foot with N >= 1,000 | rank (all -> deep) |
  |---|---|---|---|
  | Cutibacterium | 49% | 31% | 4 -> 7 |
  | Staphylococcus | 18% | 8% | 13 -> 22 |

  They are detected mostly in shallow (low-microbial-biomass) libraries. That is the dilution
  signature expected of reagent or handling contaminants, and it bears directly on T4.
- **Leclercia** goes the other way: 34% overall, 48% among libraries with N >= 1,000. At N = 295 it falls
  to 13% (rank 6 -> 9), because its reads are usually a small share.
- At N = 295, Sulfitobacter (rank 15 -> 23), Shewanella (14 -> 19) and Pseudoalteromonas (10 -> 12)
  lose the most rank. They are low-share genera that the 3.4% threshold removes.

**Recommended depth caveat for the atlas.** Prevalence ranks of the top ~10 foot genera are robust to
depth. Cutibacterium and Staphylococcus prevalence is inflated by shallow libraries. Leclercia, Shewanella
and Sulfitobacter prevalence depends on the detection threshold. Quote absolute prevalence with N stated,
and use the matched-depth table where groups of different depth are compared.

Note: under rule B, a few genera have a small non-zero matched-depth prevalence while their full-depth
prevalence is zero. Sampling noise around the 1% boundary causes this, so the "genera detected"
counts in `atlas_genus_matched_depth.tsv` should be read together with the prevalence values.
