# data/processed/

**This directory is empty in Git on purpose.** Nothing dataset-derived is redistributed from
this repository; everything below is regenerated locally from the public sources.

The primary dataset (Zenodo [10.5281/zenodo.17398082](https://doi.org/10.5281/zenodo.17398082))
is licensed **CC BY 4.0** per its record metadata, so redistributing the derived files below
would be permitted with attribution. They are still kept out of Git deliberately: they are
derived products — re-serialised spectra, assembled metadata and computed feature matrices —
whose provenance is only checkable when they are rebuilt from the authoritative source, so
this repository ships the code that builds them and leaves the data where it was published.
(The Data in Brief article describing the dataset is separately CC BY-NC-ND 4.0; that covers
the paper, not the deposited data.)

## What belongs here

| File | Shape | Built by |
|---|---|---|
| `metadata.csv` | 240 × 55 | `scripts/01_prepare_data.py --stage metadata` |
| `spectra.npy` | (240, 204) | same — ROI mean reflectance |
| `wavelengths.npy` | (204,) | same — band centres in nm |
| `band_mask.npy` | (204,) bool | same — 201 bands pass quality control |
| `features/<rep>.npz` | varies | `scripts/01_prepare_data.py --stage features` |

## How to build it

The spectral path is cheap — about four minutes and a 2.5 MB range-fetch from the 43.2 GB
archive, no bulk download:

```bash
python scripts/01_prepare_data.py --stage products
python scripts/01_prepare_data.py --stage metadata
```

That is enough for every analysis that uses the ROI mean spectrum, which is the baseline
representation throughout the study.

The 14 feature matrices in `features/` additionally need the masked cubes (4.7 GB download,
then a 1.7 GB intermediate):

```bash
python scripts/01_prepare_data.py --stage cubes      # 1-2 h, resumable, CRC-verified
python scripts/01_prepare_data.py --stage extract    # tens of minutes
python scripts/01_prepare_data.py --stage features   # ~2 minutes
```

Feature extraction is deterministic: rebuilding every matrix from the same ROI pixel records
reproduces them bit-for-bit.

Full download instructions, licence terms and expected paths: [`../README.md`](../README.md).
