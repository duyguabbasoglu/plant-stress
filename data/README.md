# data/

**No dataset and nothing derived from one is redistributed in this repository.** All six
datasets are public; the commands below fetch them and rebuild everything the code needs. Only
the README files are tracked; every data folder is git-ignored.

| Dataset | Source | Licence | Notes |
|---|---|---|---|
| Sowthistle and mallow (primary) | Zenodo [10.5281/zenodo.17398082](https://doi.org/10.5281/zenodo.17398082) | CC BY 4.0 | this file |
| Potato-NW | Zenodo [10.5281/zenodo.14267877](https://doi.org/10.5281/zenodo.14267877) | CC BY 4.0 | [`external/potato/`](external/potato/README.md) |
| Potato-CV (code name `potato2021`) | Zenodo [10.5281/zenodo.7936850](https://doi.org/10.5281/zenodo.7936850) | CC BY 4.0 | [`external/potato2021/`](external/potato2021/README.md) |
| Lettuce | Kandpal et al. 2026, supplementary data ([10.1016/j.plaphe.2026.100223](https://doi.org/10.1016/j.plaphe.2026.100223)) | CC BY 4.0 | [`external/lettuce_kandpal2026/`](external/lettuce_kandpal2026/README.md) |
| Maize | Zenodo [10.5281/zenodo.7807989](https://doi.org/10.5281/zenodo.7807989) | CC BY 4.0 | [`external/maize_vib2023/`](external/maize_vib2023/README.md) |
| Sugar beet (ADA 2025) | osnaData [10.26249/FK2/PK9YDR](https://doi.org/10.26249/FK2/PK9YDR) | CC BY 4.0 | [`docs/extension/E6_SUGARBEET_PROSPECTIVE.md`](../docs/extension/E6_SUGARBEET_PROSPECTIVE.md); raw cubes in `raw/sugarbeet_ada2025/` |

Fetch commands for the four extension datasets are in
[`docs/REPRODUCIBILITY.md`](../docs/REPRODUCIBILITY.md). The rest of this file covers the
primary dataset and Potato-NW.

```
data/
├── raw/            inputs exactly as published        (git-ignored, fetched)
│   ├── zenodo_products/   2.5 MB  ROI mean spectra, Specim XML sidecars, ENVI headers,
│   │                              published index tables (range-fetched from the 43.2 GB ZIP)
│   ├── masked_cubes/      4.7 GB  240 masked reflectance cubes (*.mat)
│   └── _zipcache/                 cached ZIP central directory
├── interim/        intermediate representations       (git-ignored, generated)
│   └── roi_pixels/        1.7 GB  one compact .npz of ROI pixels + mask per acquisition
├── processed/      analysis-ready matrices            (git-ignored, generated)
│   ├── README.md                  what belongs here and how to build it  (TRACKED)
│   ├── metadata.csv               one row per acquisition, row-aligned with spectra.npy
│   ├── spectra.npy                (240, 204) ROI mean reflectance
│   ├── wavelengths.npy            (204,) band centres in nm
│   ├── band_mask.npy              (204,) bool, 201 bands pass quality control
│   └── features/*.npz             acquisition-level feature matrices, one per representation
└── external/
    ├── potato/     external validation dataset (Potato-NW)
    │   ├── README.md              structure, integrity findings, label mapping (TRACKED)
    │   └── data/     2.7 MB       signatures + measurements  (git-ignored, fetched)
    ├── potato2021/            Potato-CV: README tracked, data/ git-ignored
    ├── lettuce_kandpal2026/   lettuce: README tracked, data/ git-ignored
    └── maize_vib2023/         maize: README tracked, data/ git-ignored
```

## Primary dataset — annual sowthistle and little mallow under abiotic stress

Brunnengraeber E., Cassidy T., Woodbridge D., Jani A.D., Sharma A.K. (2026). *Handheld
hyperspectral imaging dataset of annual sowthistle and little mallow under abiotic stress for
machine learning.* Data in Brief 66:112858.

| | |
|---|---|
| Data | <https://doi.org/10.5281/zenodo.17398082> |
| Data paper | <https://doi.org/10.1016/j.dib.2026.112858> |
| Licence (dataset) | CC BY 4.0, per the Zenodo record metadata — nothing of it, and nothing derived from it, is distributed here regardless |
| Licence (article) | CC BY-NC-ND 4.0 — applies to the Data in Brief paper, not to the dataset |
| Size | one ZIP of 43,153,956,305 bytes (43.2 GB), 7,865 entries |
| Content | 2 species × 5 treatments × 6 plants; 240 acquisitions; 204 VNIR bands, 397.32–1003.58 nm |
| Sessions | annual sowthistle 5 dates, little mallow 3 dates, 2 dates shared by both species |

The archive is never downloaded in full. Zenodo honours HTTP range requests, so
`scripts/01_prepare_data.py` reads the ZIP central directory remotely and extracts only the
members it needs, verifying each against the CRC32 recorded in that directory.

```bash
python scripts/01_prepare_data.py --stage products   # 2.5 MB, a few minutes   -> data/raw/zenodo_products/
python scripts/01_prepare_data.py --stage metadata   # ~1 minute               -> data/processed/{metadata,spectra,wavelengths,band_mask}
python scripts/01_prepare_data.py --stage cubes      # 4.7 GB, 1-2 h           -> data/raw/masked_cubes/
python scripts/01_prepare_data.py --stage extract    # tens of minutes         -> data/interim/roi_pixels/
python scripts/01_prepare_data.py --stage features   # ~2 minutes              -> data/processed/features/
```

The first two stages are cheap (2.5 MB, a few minutes) and are **the required first step after
cloning**: they rebuild `processed/metadata.csv`, `spectra.npy`, `wavelengths.npy` and
`band_mask.npy`, which is everything the ROI mean-spectrum analyses need. The three cube stages
are only needed to rebuild `processed/features/` and to train the learned spectral-spatial
models.

## External dataset — potato under water deficit and nematode stress

Lapajne J., Susič N., Vončina A., Žibrat U. (2024). *Hyperspectral imaging dataset of potato
plants exposed to water-deficient and nematode induced stress.* Zenodo.

| | |
|---|---|
| Data | <https://doi.org/10.5281/zenodo.14267877> |
| Associated publication | Lapajne J., Susič N., Vončina A., Gerič Stare B., Viaene N., Van Beek J., Nuyttens D., Širca S., Žibrat U. (2025). *Detecting nematodes in potato plants: an explainable machine learning approach for detection of potato cyst nematode infections using hyperspectral imaging.* Plant Phenomics 7(4):100127. <https://doi.org/10.1016/j.plaphe.2025.100127> |
| Licence | CC BY 4.0 |
| Size | `data.zip`, 877,155 bytes, md5 `d58ff1f583201853e49f781d916d3e1a` |
| Content | 70 plants × 3 sessions (DAI 10/40/70) = 210 plant-session signatures, VNIR + SWIR |

Its role is external validation: unlike the primary dataset it publishes **true plant
identities**, so random, plant-grouped and session-held-out splits can be compared on the same
rows. Details and label mapping: [`external/potato/README.md`](external/potato/README.md).

```bash
python scripts/06_run_external_validation.py --stage fetch   # 877 kB, MD5-verified
```

## Why nothing here is in Git

The two original Zenodo records (and the four extension records) are **CC BY 4.0** (verified against the Zenodo record metadata, not
inferred from the papers), so redistribution with attribution would be permitted. Not
vendoring the data is therefore a choice, not a licence constraint, and it is made for three
reasons: the authoritative copy should stay with the authors who published it; every array
under `processed/` is a derived product whose provenance is only verifiable if it is rebuilt
from source; and the fetch is cheap (2.5 MB range-fetched from the primary archive, 877 kB for
the potato dataset). Note that the Data in Brief *article* describing the primary dataset is
CC BY-NC-ND 4.0 — that covers the paper, not the deposited data.

What *is* in Git is this repository's own output: the analysis code, and the metrics, tables
and figures under `outputs/`. Those are measurements about the data, not copies of it.

Consequence for a fresh clone: run the two `--stage products` / `--stage metadata` commands
above before the analysis scripts. `scripts/01_prepare_data.py --help` lists what each stage
needs and produces.
