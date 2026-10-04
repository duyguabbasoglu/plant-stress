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
`scripts/05_run_deep_models.py`; every other stage runs without it.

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
dataset-derived is committed, so the analyses themselves need the four-minute data setup below
first. With no download at all:

```bash
pytest -q          # bare clone: 31 pass, 6 skip (2 need data/processed, 4 need potato data)
ruff check .
python scripts/07_make_outputs.py --stage tables     # re-assembles every table from saved results
python scripts/07_make_outputs.py --stage figures    # re-draws fig1-fig7 and figS1-S4
```

## What needs a download

| Needs | Obtained by | Cost |
|---|---|---|
| **`data/processed/` — the required first step** | `scripts/01_prepare_data.py --stage products` then `--stage metadata` | 2.5 MB range-fetch, a few minutes |
| `data/processed/features/` (14 representations) | `--stage cubes`, `--stage extract`, `--stage features` | 4.7 GB download + 1.7 GB interim, 2–3 h |
| Learned spectral–spatial models | the cube stages above, then `scripts/05_run_deep_models.py` | ~1 h CPU |
| External validation | `scripts/06_run_external_validation.py --stage fetch` | 877 kB |

Nothing dataset-derived is distributed from this repository. Both Zenodo records are CC BY 4.0,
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

* The datasets themselves, and anything derived from them. Neither archive nor any processed
  version of it is redistributed here (a choice, not a licence requirement — both records are
  CC BY 4.0); everything is fetched from Zenodo at the DOIs in `data/README.md` and rebuilt
  locally.
* True plant identities for the primary dataset — they were never published. Analyses that
  need them (plant-grouped splits with real identities) run on the potato dataset instead.
