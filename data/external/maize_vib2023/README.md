# Maize drought, VIB-UGent PHENOVISION: processed VNIR spectra (extension E4)

**Source.**
- Article: Mertens, S. et al. (2023). *Monitoring of drought stress and transpiration rate using
  proximal thermal and hyperspectral imaging in an indoor automated plant phenotyping platform.*
  Plant Methods 19:132. doi:10.1186/s13007-023-01102-1. Licence CC BY 4.0; full text in Europe
  PMC, PMC10668392.
- Data: Zenodo 10.5281/zenodo.7807989, CC BY 4.0. File `processed_data.7z`, 12.9 MB, MD5
  `de69218bb8e260bf50dbf3ec3f82076b`.
- Origin: VIB-UGent Center for Plant Systems Biology, Belgium. This laboratory is independent of
  every other dataset in this repository.

**Fetch.** Run:

```bash
PYTHONPATH=src python scripts/10_maize_vib.py --stage fetch
```

Extraction needs `py7zr` or a `7z` binary. Files land in `data/`, which is git-ignored.

## Contents used

| File | Rows | Columns |
|---|---|---|
| `TF_VNIR_intermediateLight_opt_dist_mean_sd.txt` | long format: one row per image × band | treat (Control / V5_severe), potNumber, genotype, dateTime, date, day, time, wvl (194 bands, 394–1006 nm), pixelNumber, mean_refl, sd_refl |
| `DR_VNIR_intermediateLight_opt_dist_mean.txt` | same, without genotype and day | treat (WW, WD_1.6, WD_1.4, WD_1.0, WD_0.8) |

`TF_DR_env_phys_LWIR.txt` (gas exchange, fluorescence, thermal) is present but not used in E4.

## Design facts, checked against the article and the files

- **TF experiment.** 288 imaged pots: 8 inbreds × Control / drought, 18 pots per cell (the article
  says 19 assigned per cell). All pots were watered to 2.4 g g⁻¹ until V5. Water was then withheld
  from drought pots until 1.4 g g⁻¹ (acute phase, at most 10 days) and held at that level.
  - `day` is days after V5, per plant. The article expresses time as "days after V5 (start
    drought)". Genotypes differ in developmental timing, so calendar dates are staggered.
  - Day 0 is the drought onset. Day-0 images (111 pot-dates) are the negative control.
- The processed file contains 1,460 images (1,105 pot-dates; 1–12 dates per pot). The article
  analysed 14,744 images, so this is a subset; the reason for the subsetting is not documented.
- **DR experiment.** B104 only, 26 imaged pots over 7 dates (2019-01-24 to 2019-03-01). The
  article states pots were randomly positioned. WW pots are imaged only up to 2019-02-13.
- Reflectance is the authors' per-plant mean of the "intermediate light" illumination class,
  after their white-reference calibration and plant-distance correction. In E4, images of one pot
  on one date are averaged, weighted by pixel count.
