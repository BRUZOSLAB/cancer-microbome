# 03 Verification

Checks that the taxa reported from the refined reads are real microbial DNA and not host DNA, adapter
artifacts or classifier noise. There are three rounds, in the order they were run:

| folder | date | question |
|---|---|---|
| [`01_atlas_validation/`](01_atlas_validation/) | 2026-09-25 | Are the species of the first healthy-tissue atlas credible? Per-read Kraken 2, Bracken redistribution, Kaiju concordance, BLAST nt, synthetic adapter dimers |
| [`02_verification_v2/`](02_verification_v2/) | 2026-09-26 | On the refined reads: the host noise floor at each Kraken 2 confidence, read-level checks of the questioned taxa, and flowcell (batch) association |
| [`03_verification_v3/`](03_verification_v3/) | 2026-09-28 to 10-13 | Triple confirmation of every detection in all 563 samples: Kraken 2, Kaiju and BLAST nt, each on the same reads |

The first round found the artifacts (adapter dimers, escaped cockle reads) that led to the refinement in
[`../02_refinement/`](../02_refinement/). The third round's confirmation table feeds the atlas
([`../04_atlas/`](../04_atlas/)).

## Running the scripts

Each subfolder has a `scripts/` folder. The scripts call each other through
`$COCKLE_ROOT/<folder>/scripts/`, and the v2 and v3 runners copy that folder to other nodes, so put
them there first:

```bash
source read-level/config/paths.env
rsync -a read-level/03_verification/01_atlas_validation/scripts/ "$COCKLE_ROOT/atlas_validation/scripts/"
rsync -a read-level/03_verification/02_verification_v2/scripts/  "$COCKLE_ROOT/verification_v2/scripts/"
rsync -a read-level/03_verification/03_verification_v3/scripts/  "$COCKLE_ROOT/verification_v3/scripts/"
```

Some steps used separate environments: `atlas` (conda, `../config/envs/atlas.explicit.txt`), `verify`
(`../config/envs/verify.explicit.txt`) and a `stats` venv on the `cancer` Python
(`../config/envs/stats.requirements.txt`). Several scripts call `$COCKLE_ROOT/envs/atlas/bin/python`;
recreate the environments there:

```bash
conda create -p "$COCKLE_ROOT/envs/atlas"  --file read-level/config/envs/atlas.explicit.txt
conda create -p "$COCKLE_ROOT/envs/verify" --file read-level/config/envs/verify.explicit.txt
```

## Versions

Kraken 2 2.17.1 with standard-16 of 2 April 2025, Bracken 3.1, Kaiju 1.10.2 with nr_euk, BLAST+ 2.17.0
with nt of 9 April 2025, minimap2 2.31, samtools 1.24, SeqKit 2.13.0, NCBI taxdump of 28 September 2026
(round 3).
