# G. Atlas figures without human-associated contaminants

Sensitivity figures. The headline figures are those of `../../04_atlas/figures/`, where contamination-flagged
taxa have gray names; the figures here show that the conclusions hold when those genera are removed.

- **Removed (34 genera):** every genus that `../C_contam_misassign/` rated high or moderate contamination risk
  (human skin, oral and gut taxa), with their atlas prevalences in `tables/removed_genera.tsv`.
- **Not removed:** genera flagged only by the decontam or batch screens (for example *Acinetobacter*,
  *Stenotrophomonas*, *Leclercia*); they keep the atlas's gray-name flag.
- **Recomputed, not filtered:** removing taxa shrinks each sample's denominator, so detections, prevalence,
  Wilson intervals and abundances are recomputed with `../C_contam_misassign/scripts/sensitivity.py`. Its
  no-removal run reproduces the atlas genus table exactly, which the script asserts. Kaiju's own detection rule
  is held fixed.
- 10 tissue × genus rows become detectable only after removal, all rare (`tables/taxa_new_after_removal.tsv`).
- Drawing uses the unchanged plotting functions of `make_atlas.py` and `make_bubble.py`. Genus rank only.

`make_headline_figures.py` imports the atlas scripts from `$COCKLE_ROOT/atlas` and the sensitivity code from
`../C_contam_misassign/scripts`, relative to its own folder; run it from
`$COCKLE_ROOT/analysis_20261016/G_headline_figures/` (`sbatch run.sbatch`, about 1 min).
`rebuild_atlas.sbatch` rebuilt the atlas after *Campylobacter* was added to the Kaiju host-noise list.

`tables/bubble_inputs/detections_genus_long.tsv` (26 MB) is not in the repository; the script writes it.
