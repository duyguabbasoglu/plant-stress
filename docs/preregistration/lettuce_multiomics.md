# Analysis plan — independent-laboratory test: spectra vs transcriptome vs metabolome across growouts (extension E3)

**Status: frozen before any model was fitted to this dataset.** Written 2026-12-09 after reading
the supplement's README, file structure, sample counts, label coding and the article's methods
(Europe PMC full text). The only data summaries computed before freezing were sample counts per
experiment × time point × treatment, the label-coding cross-check, the number of duplicated RNA
rows and per-experiment means of the first gene and first metabolite (to check whether the
matrices had been experiment-corrected). No label-dependent statistic and no classifier had been
computed. Deviations will be listed at the bottom.

## Dataset

Kandpal, L.M. et al. (2026) *Plant Phenomics* 8(3):100223, doi:10.1016/j.plaphe.2026.100223
(CC BY 4.0), NASA Kennedy Space Center / USDA — **a different laboratory, crop and imaging system
from all other datasets in this repository**. Lettuce 'Dragoon' in a growth chamber; drought
imposed from DAP 14 (= DAT 0) by lowering target volumetric water content from ~45 % to 20 %,
reached by DAT 5; controls stay at ~45 %. Supplementary Data (Europe PMC
PMC13308413): `mmc4.xlsx` (sample metadata; per-plant **median VNIR reflectance**, 172 bands,
401–1001 nm), `mmc1.csv` (RNA-seq, 5,000 rows × 129 samples, processed, of which 2,497 rows
duplicate another row), `mmc2.csv` (metabolomics, 677 metabolites × 129 samples, Metabolon
median-normalised, not log-transformed, 3,454 missing values).

The supplement contains the article's **omics growouts** (Experiments 4–6 in the article,
numbered 7/8/9 in the files; May, June–July and August 2024), not the HSI model-development
experiments 1–3. Every sample is a **different plant** (destructive tissue sampling), so there
are no repeated measurements of plants: this dataset tests generalisation across **independent
growouts (experimental batches)**, not across sessions of the same plants.

Label coding verified: in the spectra tab `label` 1 = Control, 0 = Drought (cross-checked with
the treatment embedded in every `sample_id`); treatment is taken from `sample_id`.

| Experiment | DAT 0 (spectra: C/D; omics: C only) | DAT 5 (C/D) | DAT 14 (C/D) |
|---|---|---|---|
| 7 | 9/9 | 9/9 | 9/9 |
| 8 | 9/9 | 9/9 | 3/9 |
| 9 | 9/9 | 9/9 | 9/9 |

## Questions

* **L1 (evaluation validity, primary).** Does withholding a whole growout reduce estimated
  drought-recognition performance relative to a random split, for spectra?
  Δ_spec = bacc(random) − bacc(leave-one-experiment-out) on identical rows.
* **L2 (representation validity, primary).** Is that reduction larger for spectra than for the
  molecular layers measured on the same plants? Δ_spec − Δ_metab and Δ_spec − Δ_rna (paired, identical rows).
* **L3 (biological-validity negative control).** At DAT 0 the drought group has not yet been
  stressed. Spectral drought-vs-control accuracy at DAT 0 should be at chance; accuracy clearly
  above chance would indicate a non-physiological confound (position/bank, tray, handling).
* **L4 (descriptive).** Per-experiment and per-time-point accuracy; modality ranking within
  versus across growouts.

## Analysis set and features

* L1/L2: DAT 5 + DAT 14 samples with all three modalities (102 plants: 36 / 30 / 36).
  L3: DAT 0 spectra (54 plants; omics at DAT 0 cover controls only).
* Spectra: 172 bands, per-row SNV (stateless). RNA: exact duplicate rows removed (keep first),
  values used as provided. Metabolome: log2; inside each training fold, metabolites with > 20 %
  missing in the training rows are dropped and remaining missing values set to half the training
  minimum of that metabolite (fitted on training rows only, applied to test rows).
* Median normalisation of metabolites and any RNA normalisation were done by the authors across
  all samples. Per-feature constant scalings are removed by the within-fold standardisation after
  log, so they cannot leak label information; whether any experiment-wise (batch) correction was
  applied is not stated and is a limitation (it would favour the omics under L2).

## Models and protocols

Same 15-configuration grid as the repository (L2 logistic regression, linear SVM, RBF SVM,
PLS-DA, PCA+LDA), selected by inner CV on training rows only.

| ID | Train | Test | Inner selection |
|---|---|---|---|
| L-R | random stratified 5-fold (stratum = experiment × DAT × treatment) | held-out plants | stratified 3-fold |
| L-W | within-experiment stratified 3-fold | same experiment | stratified 3-fold |
| L-E | leave-one-experiment-out (3 folds) | held-out growout | leave-one-experiment-out among the 2 training growouts |

DAT is not used as a feature. Each plant is one row, so random splits are already plant-disjoint;
the contrast is purely growout vs no growout boundary.

## Statistics and decision rules

Balanced accuracy, macro-F1, per-experiment and per-DAT accuracy, confusion matrices. Bootstrap
over plants stratified by experiment (2,000 resamples) for CIs and paired contrasts. L1: the
growout boundary "matters" for spectra if the CI of Δ_spec excludes 0. L2: spectra lose more if
the CI of Δ_spec − Δ_omics excludes 0. L3: confound flagged if the DAT 0 random-split CI lies
entirely above 0.5. One dataset, three growouts: conclusions about growout-level variation rest
on n = 3.

## Deviations

(none at time of writing)

---

## Amendment R (2026-12-10, after an independent review; appended, original text above unchanged)

**Bootstrap clustering.** The plan's bootstrap was implemented by resampling units *within* strata.
Where units recur across strata (plants or pots measured in several sessions or weeks), that
resampled the same unit independently in each stratum and broke the repeated-measures cluster.
The implementation now resamples each unit whole across all strata whenever units are not nested
in the strata; stratification is kept only where units are nested.
- All affected intervals were recomputed from the saved predictions; point estimates are unchanged.
- The pre-review tables are archived in `outputs/tables/archive_pre_review_2026-12-10/`.
- Intervals are conditional on the observed domains and the fixed out-of-fold predictions.
- Change log: `docs/extension/REVIEW_CORRECTIONS_2026-12-10.md`.

**Not affected by clustering:** plants are nested in experiments, so the stratified bootstrap was
already correct.

**Wording of L3.** This plan describes DAT 0 as a timepoint at which "the drought group has not yet
been" stressed. The article states only that DAT 0 is the day treatment began. Whether DAT 0
imaging and sampling preceded the start of withholding on that day is not documented, so DAT 0 is
**treatment onset, not verified pre-treatment**. The L3 rule and its outcome are unchanged; its
interpretation is downgraded from a demonstrated confound to a diagnostic warning.
