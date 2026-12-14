# F. Parasites and viruses (T10, T11)

A read-level screen of all 563 libraries for bivalve parasites and viruses, and the viral fraction of the
microbial reads. These are screening results, not diagnoses (no PCR or histology).

## Panel (`references.tsv`)

33 accessions downloaded on 2026-10-16 with md5 (`01_download_refs.sh`, `02_build_panel.py`), 306.7 Mb:
genomes of *Perkinsus marinus*, *P. olseni*, *P. chesapeaki*, *Marteilia pararefringens* (MAG, genus proxy),
*Haplosporidium nelsoni*, *Mikrocytos mackini* and *Bonamia ostreae* (control); rRNA/18S records of
*Marteilia cochillia*, *M. cocosarum*, *M. refringens*, *Minchinia* spp., *H. edule*, *Mikrocytos* and
*Bonamia*; bivalve iridovirus 1 (BiIV1, PQ846775.1) and OsHV-1 (NC_005881.2); and a cockle decoy
(mitogenome and rRNA/ITS).

## Method

1. minimap2 `-x sr` of each sample's non-host reads to the panel (`04_map.sbatch`, `03_samfilter.py`).
2. A mate passes only with identity ≥ 95%, query cover ≥ 80%, trinucleotide entropy ≥ 4.5 bits, a best hit
   unique to one target, no equal decoy hit, and outside the panel mask (`refs/panel_mask.tsv`: Kraken 2
   non-target windows, panel regions shared with the host, positions hit by pure cockle reads;
   `11_hostmask.sbatch`, `12_mask.py`). Mates of a pair must agree.
3. Controls: 2 M pure cockle fragments (1 read passes, in a host-shared region of BiIV1, then masked); index
   hopping (the 72 flowcell-mates of the strongest BiIV1 sample carry 0–7 pairs).
4. megablast of 4,270 subsampled passing reads against nt (`08_blast.sbatch`, `09_blast_verdicts.py`).
5. Detection levels (`05_aggregate.py`, `07_stats.py`): the atlas rule (target scored as one more genus in the
   atlas denominator), ≥ 10 pairs, BLAST-supported, BLAST-confirmed; each with a Wilson interval, a cluster
   bootstrap over sites and an ICC.
6. Viral fraction from the Kraken 2 and Kaiju results (`06_viral_fraction.py`); cross-check with Kaiju
   (`10_kaiju_targets.py`).
7. BiIV1 assembly with MEGAHIT 1.2.9 (`13_assemble_biiv1.sbatch`, `14_assembly_summary.py`); contigs checked
   by BLAST against PQ846775.1 (geNomad and CheckV were not available).

## Results (`parasite_screen.tsv`, all 563 samples)

| target | ≥ 10 pairs | atlas rule | BLAST-confirmed | BLAST-confirmed in tumors (61) |
|---|---|---|---|---|
| *Perkinsus* | 0 | 0 | 0 | 0 |
| *Marteilia* | 23 | 14 | 22 | 0 |
| Haplosporidia | 31 | 12 | 5 | 0 |
| *Mikrocytos*-like | 44 | 25 | 10 | 1 |
| *Bonamia* (control) | 13 | 2 | 2 | 0 |
| OsHV-1 (control) | 0 | 0 | 0 | 0 |
| BiIV1 | 20 | 14 | 20 | 3 |

- ***Perkinsus*** was not detected: prevalence < 0.7% (Wilson), < 9.9% if animals at a site are treated as one.
  Kaiju's *Perkinsus* hits are not supported; their BLAST top hits are dinoflagellates.
- ***Marteilia***: 18/438 healthy foot and 4/17 mantle samples (BLAST-confirmed). rRNA reads best match *M. cochillia* in
  Galicia and *M. cocosarum* in Dublin and Wales.
- **Haplosporidia**: *H. edule* and a *Minchinia* sp. described from *C. edule*. **Mikrocytos-like** reads
  (about 96.7% identity across the *M. mackini* genome) suggest a related, unnamed species.
- **BiIV1**: one WGA tumor library (EUCE18_1027H-wga, Muros) gives a single 184,825-bp contig covering 99.3%
  of PQ846775.1 at 97.4–98.9% identity, a near-complete BiIV1-like genome. Partial signal in other libraries;
  the signal clusters at Muros. The Kraken 2 database does not contain BiIV1.
- **Viral fraction**: viral reads are 0.13% of microbial reads in native libraries and 25.5% in WGA libraries;
  99.9% are circular ssDNA viruses, the known bias of phi29 amplification.

*Perkinsus*, *Marteilia* and the haplosporidians were not confirmed in any of the 61 tumors (prevalence below
6%); the *Mikrocytos*-like organism was confirmed in one. They are unlikely to confound the tumor comparison.

References: *M. cocosarum*, Skujina et al. 2022, J Invertebr Pathol 192:107786, doi:10.1016/j.jip.2022.107786;
BiIV1, Hooper et al. 2025, Microb Genom 11(9):001494, doi:10.1099/mgen.0.001494.

Not in the repository: the raw BLAST output `blast/passing_mates.nt.tsv` (5.5 MB), written by
`scripts/08_blast.sbatch` and scored by `scripts/09_blast_verdicts.py`.
