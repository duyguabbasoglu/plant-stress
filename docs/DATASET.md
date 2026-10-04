# Datasets

What the two datasets contain and how the repository represents them. How to obtain them:
[`data/README.md`](../data/README.md). Independent verification of every claim below against
the archives themselves: [`DATASET_AUDIT.md`](DATASET_AUDIT.md).

## 1. Primary dataset — two weed species under abiotic stress

Brunnengraeber et al. (2026), *Data in Brief* 66:112858
([paper](https://doi.org/10.1016/j.dib.2026.112858) ·
[data](https://doi.org/10.5281/zenodo.17398082) · dataset CC BY 4.0 · article CC BY-NC-ND 4.0).

Handheld Specim IQ VNIR imaging of potted plants in a greenhouse, re-imaged over several weeks.

| | |
|---|---|
| Species | annual sowthistle (*Sonchus oleraceus*), little mallow (*Malva parviflora*) |
| Treatments | `standard` (control), `drought`, `overwater`, `highfert`, `lowfert` |
| Replicates | 6 plants per species × treatment × session |
| Acquisitions | 150 sowthistle + 90 mallow = **240** |
| Spectral axis | 204 bands, 397.32–1003.58 nm, ~2.98 nm spacing (7 nm optical FWHM) |
| Spatial | 512 × 512 pixels, float32 reflectance, BIL |

### Sessions

| Species | Session dates |
|---|---|
| annual sowthistle | 2025-01-06, 01-09, 01-15, **01-24**, **02-05** |
| little mallow | **2025-01-24**, **02-05**, 03-03 |

The two bold dates are **shared**: both species were imaged on them. Every cross-species
protocol in this repository is defined relative to that overlap, because part of the target
data would otherwise come from the same days as part of the source data.

### Archive layout (what the fetch stages read)

```
Publish_Data/<Species>_Data/<treatment>/<session>/<capture_id>/
    metadata/<id>.xml                       acquisition timestamp, free-text description
    results/REFLECTANCE_<id>.hdr            wavelengths, geometry
    results/REFLECTANCE_<id>_masked_cube.mat   ROI-masked cube (cube stages only)
Publish_Data/<Species>_Data/<treatment>/summary_metrics/
    average_reflectance/REFLECTANCE_<id>_mean_spectrum.csv   204 ROI-mean values
    <SP>_<Treat>_MeanMetrics/meanMetrics_REFLECTANCE_<id>.csv  published NDVI/RedEdge/PRI/ratio
    all_mean_metrics.csv                    adds the published SpectralEntropy
```

Little mallow session folders are named `Data_Jan24` for two treatments and `Jan24` for the
other three; `plant_stress.data.loader._session_label` normalises this.

### The analysis unit

**One row = one acquisition** = one image of one plant on one date, represented by the ROI mean
reflectance. Pixels inside one ROI are not independent samples, so they are never used as rows;
pixel- and patch-level information enters only as per-acquisition summaries (`data/processed/
features/`) or inside learned models whose sampled patches carry their acquisition ID.

### `data/processed/` (git-ignored; rebuilt by `scripts/01_prepare_data.py`)

| File | Shape | Content |
|---|---|---|
| `metadata.csv` | 240 × 55 | one row per acquisition, row-aligned with `spectra.npy` |
| `spectra.npy` | (240, 204) | ROI mean reflectance as published |
| `wavelengths.npy` | (204,) | band centres in nm |
| `band_mask.npy` | (204,) bool | 201 bands pass quality control |
| `features/<rep>.npz` | varies | `X`, `sample_id`, `feature_names` per representation |

Columns of `metadata.csv` that the rest of the code depends on:

| Column | Meaning |
|---|---|
| `sample_id` | `species\|treatment\|session\|capture_id` — the join key everywhere |
| `species`, `treatment` | folder-derived labels; `stress_binary` is `standard` vs the rest |
| `session`, `session_index` | acquisition session, and its 0-based order within the species |
| `session_date` | the session's calendar date; **the grouping unit for temporal protocols** |
| `capture_timestamp_date`, `clock_anomaly` | per-image instrument timestamp and whether it disagrees with its session |
| `description_raw`, `description_code`, `description_treatment` | camera free-text label, decoded; used only to cross-check the folder label |
| `within_session_rank`, `putative_plant_id` | imaging-order proxy for plant identity (see below) |
| `published_*`, `recomputed_*` | published vegetation indices and our recomputation of them |

`session_date` is the modal instrument timestamp within a session folder, not the per-image
timestamp: 26 of 240 images carry a day/month-transposed camera clock, so folder membership
is authoritative for grouping and deviating images are flagged in `clock_anomaly` rather than
dropped or silently trusted.

### Plant identity is not published

The archive contains no plant IDs. Imaging order within a session is the only candidate proxy,
and it was **tested**, not assumed: a permutation test over rank assignments found no evidence
that same-rank images across sessions are more similar than differently-ranked ones
(`outputs/tables/data_audit/audit_plant_identity_test.json`). `putative_plant_id` is therefore
used only for the diagnostic `S0p` split and for the permutation null, never as if it were a
real identity. Plant-level leakage in this dataset cannot be ruled out — which is why the
external potato dataset is part of the study.

### Band quality control

Three of the 204 bands are dropped by `plant_stress.data.loader.band_quality`: 397.32 nm and
400.20 nm at the sensor's low-sensitivity blue edge, and the truncated 1003.58 nm column
(neighbour correlation 0.18 against >0.97 everywhere else). This matters beyond cosmetics —
SNV divides each spectrum by its standard deviation *across bands*, so one wild band perturbs
every normalised value. All experiments share the resulting 201-band set.

## 2. External dataset — potato under water deficit and nematode stress

Lapajne et al. (2024) ([data](https://doi.org/10.5281/zenodo.14267877) · CC BY 4.0).
Analysed by Lapajne et al. (2025), *Plant Phenomics* 7(4):100127
([associated publication](https://doi.org/10.1016/j.plaphe.2025.100127)), which names this
Zenodo record in its data-availability statement. *Plants* 13(14):1918 by overlapping authors
is a **different** potato experiment (cultivars KIS Krka and KIS Savinja, 2022, no nematodes,
Zenodo 7936850) and is not the publication behind these data.

| | |
|---|---|
| Plants | 70, each imaged at DAI 10, 40 and 70 → **210** plant-session signatures |
| Design | Watering {WW, WD} × Nematode {control, *G. pallida* L/H, *G. rostochiensis* L/H}, 7 plants per cell |
| Spectral axis | 160 VNIR + 288 SWIR bands, 409.76–2509.55 nm |
| Unit | one SNV-normalised plant-mean signature per plant × session |

Its role here is external validation, because it publishes **true plant identities**. That
makes it possible to measure separately what a random split, a plant-grouped split and a
held-out-session split cost on identical rows — the question the primary dataset cannot answer
on its own.

Structure, integrity findings (three duplicated DAI-10 signatures, averaged) and the full label
mapping: [`../data/external/potato/README.md`](../data/external/potato/README.md).
