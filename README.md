# Plant Stress Hyperspectral Analysis

A re-analysis of public longitudinal greenhouse hyperspectral (HSI) plant-stress data in which
the **evaluation protocol is the object of study**. Longitudinal HSI datasets re-image the same
plants over weeks, so temporal (session), species and representation shift are entangled: a
model validated with a random split is largely being asked to recognise acquisitions it has
already seen the neighbours of. This repository separates those shifts and measures each one on
identical held-out rows.

Two datasets are used: a two-species weed dataset (annual sowthistle and little mallow, 240
acquisitions over 5 and 3 imaging sessions) and, as external validation, a potato dataset that
publishes **true plant identities**, which the weed dataset does not. Neither dataset is
redistributed here. All results — every table and figure — are committed, so the findings can
be read without running anything.

## Research question

How should temporal (session), species and representation shift be separated and evaluated in
longitudinal hyperspectral plant-stress recognition — and how much of the performance reported
under a random split survives a held-out imaging session, an unseen plant, or a different
species?

Concretely, the repository implements a **shift ladder**: a sequence of protocols evaluated on
the *same* target acquisitions, differing only in what the training set is allowed to contain
(the same session, the same plant, the same species, the same calendar date). Each rung isolates
one source of optimism. Cross-species results are interpreted only after the source model has
passed a permutation test of its own temporal validity.

## Datasets

Neither dataset is redistributed here. Download instructions, licence terms and expected local
paths: [`data/README.md`](data/README.md). Structure and verification:
[`docs/DATASET.md`](docs/DATASET.md), [`docs/DATASET_AUDIT.md`](docs/DATASET_AUDIT.md).

**Primary — annual sowthistle and little mallow under abiotic stress** (Brunnengraeber et al.,
2026). 2 species × 5 treatments (`standard`, `drought`, `overwater`, `highfert`, `lowfert`) × 6
plants = 240 acquisitions; 204 VNIR bands, 397–1004 nm; sowthistle imaged on 5 dates, mallow on
3, with 2 dates shared by both species. The Zenodo dataset record is licensed CC BY 4.0;
the Data in Brief article itself is CC BY-NC-ND 4.0. The two are separate.

* Data: <https://doi.org/10.5281/zenodo.17398082>
* Data paper: <https://doi.org/10.1016/j.dib.2026.112858>

**External — potato under water deficit and nematode stress** (Lapajne et al., 2024). 70 plants
× 3 sessions = 210 plant-session signatures, VNIR + SWIR. Licence CC BY 4.0. Used for external
validation because it publishes true plant IDs, which makes it possible to compare random,
plant-grouped and session-held-out splits on identical rows.

* Data: <https://doi.org/10.5281/zenodo.14267877>
* Associated publication: <https://doi.org/10.1016/j.plaphe.2025.100127> (Lapajne et al.,
  2025, *Plant Phenomics* 7(4):100127 — the paper that analyses this experiment)

## Repository structure

```
configs/default.yaml        seed, dataset references and DOIs, shared dates
data/                       README.md explains every folder
  processed/                  spectra, metadata, band mask, feature matrices (git-ignored,
                              rebuilt by scripts/01 - see data/processed/README.md)
  raw/, interim/              fetched archive products, masked cubes, ROI pixels (git-ignored)
  external/potato/            external dataset notes (payload git-ignored)
src/plant_stress/           the installable package
  data/                       archive fetch, metadata assembly, loading, potato dataset
  features/                   SNV preprocessing, spectral features, cube-derived representations
  models/                     PLS-DA and the compact learned spectral-spatial models
  evaluation/                 protocols, nested selection, metrics, bootstraps, validity test
  analysis/                   EDA, variance partition, water probe, error analysis
  reporting/                  figures, tables, key-number index, self-audit
  utils/                      paths, config, seeding, logging, plotting
scripts/                    01_prepare_data … 07_make_outputs, one per stage, all with --help
tests/                      data, preprocessing, protocol and leakage-guard tests
outputs/                    tables/ and figures/ (committed); README.md maps each to its script
docs/                       DATASET, DATASET_AUDIT, METHODOLOGY, REPRODUCIBILITY, SELF_AUDIT,
                            preregistration/
```

## Installation

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

Python ≥ 3.12. `torch` is needed only for `scripts/05_run_deep_models.py`; everything else runs
without it.

## Data setup

No dataset, and nothing derived from one, is included. Both records permit redistribution
(primary CC BY 4.0, potato CC BY 4.0); keeping dataset-derived arrays out of Git is this
repository's own choice, so that the authoritative copy stays with its authors and every
array is provably reproducible from the public source
([`data/processed/README.md`](data/processed/README.md) explains the reasoning). **Run this
first after cloning.** It range-fetches 2.5 MB out of the 43.2 GB archive, never the archive
itself, and takes a few minutes:

```bash
python scripts/01_prepare_data.py --stage products       # ROI spectra, metadata sidecars, headers
python scripts/01_prepare_data.py --stage metadata       # spectra.npy, band QC, integrity audit
python scripts/06_run_external_validation.py --stage fetch   # 877 kB potato data, MD5-verified
```

That is everything the ROI mean-spectrum analyses need. The 14 cube-derived feature matrices
additionally require a 4.7 GB download — see [`data/README.md`](data/README.md) for those
stages and the full layout.

## Reproduce the analyses

After the data setup above:

```bash
python scripts/02_explore_data.py --stage all                              # EDA, variance partition, water probe
python scripts/03_run_shift_protocols.py --stage run       --rep mean_spectrum
python scripts/03_run_shift_protocols.py --stage summarise --rep mean_spectrum
python scripts/04_compare_representations.py                               # representation ablation
python scripts/06_run_external_validation.py --stage all                   # potato P0-P4f
python scripts/07_make_outputs.py --stage all                              # tables, figures, key numbers, self-audit
```

Heavier stages (`--rep all`, the permutation test, the learned models) and their runtimes are
documented in each script's `--help` and in
[`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Outputs

[`outputs/tables/`](outputs/tables) holds every number, [`outputs/figures/`](outputs/figures)
the figures `fig1`–`fig7` plus `supplement/figS1`–`figS7`.
[`outputs/tables/key_numbers.csv`](outputs/tables/key_numbers.csv) maps each headline number
back to the table and row filter it came from. [`outputs/README.md`](outputs/README.md)
explains which script produces what.

## Tests

```bash
pytest -q
```

37 tests, all of which pass once the data setup above has run. On a bare clone, two skip
(they read `data/processed/`) and four more skip if the potato dataset has not been fetched.
They are correctness guards, not smoke tests: split disjointness, held-out dates
genuinely absent from training and from model selection, no acquisition shared between a
learned model's train/validation/test patches, PCA fitted on training acquisitions only, and
true plant grouping in the potato protocols.

## Notes on evaluation

* **Session holdout is the primary protocol.** It is the evaluation that matches deployment on
  a new imaging day. Random and plant-grouped splits are reported as diagnostics, not results.
* **Plant grouping.** The primary dataset publishes no plant IDs. Imaging order was tested as a
  proxy and showed no evidence of tracking a persistent plant, so it is used only for a
  diagnostic split and a permutation null. True plant IDs exist only in the potato data, which
  is why that dataset is part of the study.
* **Cross-species evaluation** is interpreted only when the source model passes a permutation
  test of its own held-out-session pipeline
  ([`docs/preregistration/source_validity_criterion.md`](docs/preregistration/source_validity_criterion.md)).
  A model that cannot generalise across its own sessions cannot support a claim about another
  species.
* **Leakage prevention.** Model selection uses training rows only, by leave-one-session-out
  within the training set; every fitted step (scaler, PCA, classifier) lives inside the
  pipeline; pixels, patches and bags never cross an acquisition's split boundary; target-selected
  numbers are stored separately and labelled exploratory. These are asserted at run time, in
  `tests/`, and re-derived from the saved predictions by
  [`docs/SELF_AUDIT.md`](docs/SELF_AUDIT.md).

Full method: [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md).

## Project status

Research codebase under active development.
