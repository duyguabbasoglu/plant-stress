# Reproducibility

What is reproducible from a fresh clone, what needs a download first, and exactly which
command produces which file.

## Environment

Python ≥ 3.12. The tracked results were produced with the pinned versions in
`requirements.txt` (Python 3.12.14, macOS arm64, CPU only).

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

`pip install -e .` puts `plant_stress` on the path; without it, scripts and tests must be run
from the repository root with `PYTHONPATH=src`. `torch` is needed only by
`scripts/05_run_deep_models.py`, and `imagecodecs` and `pyarrow` only by
`scripts/13_sugarbeet.py`. The maize download needs `py7zr` or a `7z` binary to unpack its
archive. Every other stage runs without them.

Every run records its own environment — Python, platform, NumPy/scikit-learn/SciPy/pandas/
matplotlib/UMAP/torch versions, seed and git commit — through
`plant_stress.utils.common.environment_report()`, stored in
`outputs/tables/data_audit/dataset_summary.json`.

## Seeds and determinism

One seed, `20260914`, set in `configs/default.yaml` and applied by
`plant_stress.utils.common.set_seed()` at the start of every script to `random`, NumPy,
`PYTHONHASHSEED` and (when installed) torch including MPS.

Deterministic given that seed: all split enumeration, all classical model fitting and
selection, every bootstrap and permutation, and UMAP (`random_state=0`). Ties in model
selection break on the first maximum of a fixed candidate order, so selection is deterministic
rather than order-dependent.

Learned models are seeded per run and executed for three seeds (0, 1, 2); results are reported
as mean ± SD over seeds, never from a single seed. Exact bit-level reproduction of the torch
runs depends on the BLAS/backend build, so small deviations in the last decimals are expected
across machines; the classical pipeline does not have that caveat.

## What runs without any download

`outputs/` is committed, so every result can be read and re-plotted from a fresh clone. Nothing
dataset-derived is committed, so the analyses themselves need the data setup below first. With
no download at all:

```bash
python -m pytest -q   # fresh clone: 58 pass, 12 skip (they need downloaded data); 70 pass with data
uvx ruff check .      # or: pip install -e ".[dev]" && ruff check .
python scripts/07_make_outputs.py --stage tables     # re-assembles every table from saved results
python scripts/07_make_outputs.py --stage figures    # re-draws fig1-fig7 and figS1-S4
```

## What needs a download

| Needs | Obtained by | Cost |
|---|---|---|
| **`data/processed/` — the required first step** | `scripts/01_prepare_data.py --stage products` then `--stage metadata` | 2.5 MB range-fetch, a few minutes |
| `data/processed/features/` (14 representations) | `--stage cubes`, `--stage extract`, `--stage features` | 4.7 GB download + 1.7 GB interim, 2–3 h |
| Learned spectral–spatial models | the cube stages above, then `scripts/05_run_deep_models.py` | ~1 h CPU |
| External validation (Potato-NW) | `scripts/06_run_external_validation.py --stage fetch` | 877 kB |
| Potato-CV (E2) | `scripts/08_potato2021.py --stage manifest`, then `--stage fetch` | ~5 MB listings; ~5.9 GB range reads, tiles reduced to statistics, 1–2 h |
| Lettuce (E3) | `scripts/09_lettuce_multiomics.py --stage fetch` | ~25 MB |
| Maize (E4, E5) | `scripts/10_maize_vib.py --stage fetch` | 12.9 MB |
| Sugar beet (E6) | `scripts/13_sugarbeet.py --stage download` | ~23 GB transferred, 1.9 GB kept after extraction |

Each dataset README lists its source, licence, checksum and layout:
[`data/README.md`](../data/README.md) and `data/external/*/README.md`.

Nothing dataset-derived is distributed from this repository. All six source records are CC BY 4.0,
so this is a deliberate choice rather than a licence constraint: derived arrays are only
provenance-checkable when rebuilt from the authoritative source, so they are rebuilt locally
instead. (The Data in Brief article describing the primary dataset is separately
CC BY-NC-ND 4.0; that covers the paper, not the data.) Reasoning and build commands:
[`../data/processed/README.md`](../data/processed/README.md); download instructions and licence
terms: [`../data/README.md`](../data/README.md).

## After the data setup

```bash
python scripts/02_explore_data.py --stage all
python scripts/03_run_shift_protocols.py --stage run       --rep mean_spectrum
python scripts/03_run_shift_protocols.py --stage summarise --rep mean_spectrum
python scripts/04_compare_representations.py
python scripts/06_run_external_validation.py --stage all
python scripts/07_make_outputs.py --stage all
```

## Extension analyses (E1–E6) and consolidation

These use the four further datasets above. Every analysis plan is in
[`preregistration/`](preregistration/) and every result report in [`extension/`](extension/).
Each script lists its stages in `--help` and in its docstring.

```bash
# E1 Potato-NW physiology (not part of `--stage all`, which reproduces the original results only)
python scripts/06_run_external_validation.py --stage physiology
python scripts/06_run_external_validation.py --stage physiology-audit
python scripts/06_run_external_validation.py --stage physiology-figure

# E2 Potato-CV replication (code name potato2021)
python scripts/08_potato2021.py --stage all          # manifest, fetch, run, summarise, variance, tiers, figure

# E3 lettuce spectra vs transcriptome vs metabolome
python scripts/09_lettuce_multiomics.py --stage all  # fetch, run, summarise, posthoc

# E4 maize, independent laboratory
python scripts/10_maize_vib.py --stage all           # fetch, run, summarise

# E5 maize physiology vs spectra
python scripts/14_maize_physiology.py --stage all    # audit, predict, summarise, figures

# E6 sugar beet prospective checklist test
python scripts/13_sugarbeet.py --stage all           # download, features, audit, checks, figures (prospective plan)
python scripts/13_sugarbeet.py --stage posthoc       # post-hoc: uncorrected values, corrected-image mask
python scripts/13_sugarbeet.py --stage refaudit      # post-review: exact shared-reference audit
python scripts/13_sugarbeet.py --stage refaware      # post-review: reference-aware sensitivity analyses

# Consolidation across datasets
python scripts/11_consolidation.py --stage headlines     # recomputed headline numbers, leakage checks
python scripts/11_consolidation.py --stage krka          # Potato-CV leave-one-control-out (~25 min)
python scripts/11_consolidation.py --stage fulltiles     # 40 complete Potato-CV tiles (~250 MB, not kept)
python scripts/11_consolidation.py --stage prefix        # tile prefix vs full tiles
python scripts/11_consolidation.py --stage lettuce       # lettuce record-structure checks
python scripts/11_consolidation.py --stage maize         # maize day-0 audit
python scripts/11_consolidation.py --stage e1            # Potato-NW dimension-matched check
python scripts/11_consolidation.py --stage calibration   # ranking and calibration under shift
python scripts/11_consolidation.py --stage methods       # exploratory methods (frozen plan)
python scripts/11_consolidation.py --stage review        # clustered intervals after the review (saved predictions)
python scripts/11_consolidation.py --stage figures       # figures C1-C6 and the results table
python scripts/11_consolidation.py --stage readme        # the README figure
```

The E6 black reference is pinned to a GitHub commit and checked by SHA-256. Dataset versions and
checksums are written to `outputs/tables/sugarbeet/provenance.csv`. The analysis plans were
frozen internally (hashes kept in a local log); none was registered with an independent public
registry.

## Stage-by-stage

| Stage | Command | Produces | Runtime |
|---|---|---|---|
| 01 prepare | `scripts/01_prepare_data.py --stage {products,metadata,cubes,extract,features}` | `data/raw/`, `data/processed/`, `outputs/tables/data_audit/` | minutes to hours |
| 02 explore | `scripts/02_explore_data.py --stage {eda,variance,probe,all}` | `outputs/tables/{eda,variance_partition,probe}/`, `figS5–S7` | ~2 min |
| 03 protocols | `scripts/03_run_shift_protocols.py --stage {run,summarise,permutation} --rep <name>\|all` | `outputs/tables/shift/` | 10–90 s per representation (`run`); hours (`permutation`) |
| 04 representations | `scripts/04_compare_representations.py` | `outputs/tables/representations/` | ~10 min |
| 05 learned models | `scripts/05_run_deep_models.py --stage {train,summarise,all}` | `outputs/tables/deep/` | ~1 h train, ~4 min summarise |
| 06 external | `scripts/06_run_external_validation.py --stage {fetch,run,summarise,sanity,all}` | `outputs/tables/potato/` | ~5 min |
| 07 outputs | `scripts/07_make_outputs.py --stage {errors,tables,figures,key-numbers,audit,all}` | `outputs/tables/*.csv`, `outputs/figures/`, `docs/SELF_AUDIT.md` | ~3 min |

Every script has `--help` with its own inputs, outputs and runtimes. Stage 07 fits nothing: it
reads saved tables only, so figures and tables cannot disagree with the numbers they came from.

## Full rebuild order

```bash
python scripts/01_prepare_data.py --stage all                        # needs network; hours
python scripts/02_explore_data.py --stage all
python scripts/03_run_shift_protocols.py --stage run       --rep all
python scripts/03_run_shift_protocols.py --stage run       --rep all --label-sensitivity
python scripts/03_run_shift_protocols.py --stage summarise --rep all
python scripts/03_run_shift_protocols.py --stage permutation --rep all   # hours
python scripts/04_compare_representations.py
python scripts/05_run_deep_models.py --stage all                     # needs torch + cube stages
python scripts/06_run_external_validation.py --stage all
python scripts/07_make_outputs.py --stage all
```

## Traceability

* `outputs/tables/key_numbers.csv` — every headline number with the table and row filter it
  came from. Regenerated by `scripts/07_make_outputs.py --stage key-numbers`.
* `docs/SELF_AUDIT.md` — re-derives split disjointness, date exclusion, source-only selection,
  learned-model leakage and true potato plant grouping *from the saved prediction files*, not
  from the code's intentions, and checks that every number quoted in the documentation appears
  in a saved table. Regenerated by `scripts/07_make_outputs.py --stage audit`.
* `outputs/logs/` is git-ignored: logs are run records, not results.

## What cannot be reproduced here

* The datasets themselves, and anything derived from them. No archive or processed version of
  one is redistributed here (a choice, not a licence requirement: all six records are CC BY 4.0);
  everything is fetched from the original repositories listed in `data/README.md` and rebuilt
  locally.
* True plant identities for the primary dataset — they were never published. Analyses that
  need them (plant-grouped splits with real identities) run on the potato dataset instead.
