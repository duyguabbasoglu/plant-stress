# Lettuce drought: hyperspectral + transcriptome + metabolome (extension E3)

**Source.** Kandpal, L.M. et al. (2026). *Plant Phenomics* 8(3):100223.
doi:10.1016/j.plaphe.2026.100223. Licence CC BY 4.0. NASA Kennedy Space Center / USDA.
Supplementary Data come from Europe PMC (PMC13308413), endpoint
`https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13308413/supplementaryFiles`.
The package MD5 is `c87eed8e11a002201814f1c33b7f6cf5`.

**Fetch.**

```bash
PYTHONPATH=src python scripts/09_lettuce_multiomics.py --stage fetch
```

This writes `mmc1.csv`, `mmc2.csv` and `mmc4.xlsx` to `data/`, which is git-ignored. Nothing
dataset-derived is redistributed from this repository.

| File | Content | As distributed |
|---|---|---|
| `mmc4.xlsx` · `HSI_Reflectance_Spectra_Median` | 156 plants × 172 VNIR bands (401–1001 nm), per-plant **median** reflectance; `label`; `n_B` and `B_levels` (banks contributing to the spectrum) | label 1 = Control, 0 = Drought, verified against the treatment embedded in `sample_id` |
| `mmc4.xlsx` · `HSI_Omics_Metadata` | 129 omics samples with sample identifiers | — |
| `mmc1.csv` | RNA-seq, 5,000 rows × 129 samples, processed | 2,497 rows exactly duplicate another row; duplicates are dropped (first kept) |
| `mmc2.csv` | Metabolomics, 677 metabolites × 129 samples | Metabolon median-normalised, not log-transformed; 3,454 missing values |

## Design facts checked on the files

- The supplement holds the article's **omics growouts**, Experiments 4–6. The files number them
  7/8/9 (May, June–July and August 2024). The HSI model-development experiments 1–3 are **not**
  included.
- Sampling is destructive, so every row is a **different plant**. The dataset tests generalisation
  across independent growouts (experimental batches), not across sessions of the same plants.
- Spectra are available at DAT 0, 5 and 14 for both treatments. Omics at DAT 0 cover controls only.
  The main analysis set (DAT 5 + 14, all three modalities) has 102 plants: 36, 30 and 36 per
  experiment. Experiment 8 at DAT 14 has 3 controls and 9 drought plants.
- The **bank** columns record which chamber/imaging banks contributed to a plant's median spectrum.
  In experiments 7 and 8 at DAT 0 and DAT 5, the bank set never overlaps between treatments.
  Only drought plants include bank B4 (67 % of drought plants, 0 % of controls). This is a
  location/handling variable confounded with treatment. It was found **after** the frozen DAT 0
  negative control failed. See `outputs/tables/lettuce/posthoc_bank_*.csv` and
  `docs/extension/E3_LETTUCE_MULTIOMICS.md`.
- Whether the authors applied experiment-wise (batch) correction to the omics matrices is not
  stated. Per-experiment means of the first gene and metabolite were inspected for this purpose
  only; such a correction cannot be ruled out.
