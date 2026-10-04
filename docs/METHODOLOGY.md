# Methodology

What is modelled, how data are split, which guarantees are enforced in code, and how
uncertainty is estimated. Dataset facts: `docs/DATASET.md`; independent verification: `docs/DATASET_AUDIT.md`.
Pre-specified analysis records: `docs/preregistration/`.

| Component | Code | Tests |
|---|---|---|
| Weeds shift protocols, nested selection | `src/plant_stress/evaluation/protocols.py`, `shift_run.py`, `shift_summary.py` | `tests/test_protocols.py` |
| Source-validity permutation test | `src/plant_stress/evaluation/validity.py` | `tests/test_protocols.py` (selection blindness) |
| Representations | `src/plant_stress/features/cube.py`, `src/plant_stress/features/representations.py` | — (row-wise by construction; SNV test in `tests/test_preprocessing.py`) |
| Learned models | `src/plant_stress/models/deep.py`, `src/plant_stress/evaluation/deep_run.py` | `tests/test_leakage_guards.py` |
| External potato protocols | `src/plant_stress/data/potato.py`, `src/plant_stress/evaluation/potato.py` | `tests/test_external_validation.py` |
| Statistics | `src/plant_stress/evaluation/stats.py`, `src/plant_stress/analysis/variance_partition.py`, `src/plant_stress/analysis/error_analysis.py` | `tests/test_protocols.py`, `tests/test_analysis.py` |

## 1. Unit of analysis

**One row = one acquisition** (one image of one plant on one date). A cube holds 10³–10⁵ ROI
pixels of the same plant at the same time; treating pixels or patches as independent samples
would inflate *n* without adding biological replication and would leak through spatial
autocorrelation. Pixel- and patch-based representations are allowed only as *summaries of one
acquisition* or inside learned models whose sampled units carry their acquisition ID; no
acquisition ever contributes to more than one of train / validation / test (asserted on the
sampled index tables in every learned-model run). For the potato dataset the unit is one
plant-mean signature per plant × session.

## 2. Nested, source-only model selection

For every split, one of 15 configurations — L2 logistic regression (C ∈ {0.01, 0.1, 1}), linear
SVM (C ∈ {0.001, 0.01, 0.1}), RBF SVM (C ∈ {1, 10, 100}), PLS-DA (3/5/10 components), PCA+LDA
(5/10/20 components) — is selected by leave-one-session-out CV **on the training rows only**
(stratified 3-fold when training has a single session), refit on all training rows, and applied
once to the test rows. Ties go to the first (simplest) configuration. SNV (stateless) →
StandardScaler → (PCA) → classifier live in one sklearn Pipeline, so every fitted step is
estimated inside the training fold. The test score of every configuration is also stored
(`exploratory_*.csv`) and labelled *target-selected*; it is never a headline number.

The preliminary (V1) analysis reported the best of seven model families chosen on the test folds;
that practice was replaced by this nested procedure, which lowered the sowthistle held-out-session
estimate (V1 0.593 → final 0.473; V1 values are kept only as a labelled historical comparison).

## 3. Primary-dataset protocols (shift ladder)

| Protocol | Train | Test | Shift measured |
|---|---|---|---|
| S0 | random 80 % of a species (5-fold) | remaining 20 % | none (diagnostic only) |
| S0p | imaging-order proxy-plant grouped 5-fold | held-out proxy plants | proxy identity only (diagnostic) |
| S1 | species, all other sessions | species, one held-out session | temporal / session |
| S4 | earliest *k* sessions | next / all later sessions | forward temporal |
| S2 | all source-species sessions (includes shared date *d*) | target species at *d* | species (acquisition day represented) |
| S2m | S2 minus one *other* source session | target at *d* | size control for S3 |
| S3 | source without date *d* (also excluded from selection) | target at *d* | species + unseen date |
| S5 | all source sessions | all target sessions | full cross-species domain |

L0 (S0), L1 (S1), L2 (S2) and L3 (S3) are evaluated on the **identical** target acquisitions (both
shared dates, 60 per direction), which permits paired contrasts: temporal (S0→S1), species at a
matched calendar date (S1→S2), date removal (S2→S3), with S2m→S3 controlling for training size.
Calendar-date matching controls acquisition-day conditions, not developmental stage; S2 is
therefore called *same-calendar-date*, never stage-matched.

Tasks: 5-way treatment (chance 0.20) and control vs stressed (chance 0.50). Primary metric:
balanced accuracy; macro-F1, per-class recall and confusion matrices are also saved.

## 4. Source temporal-validity criterion

Full, pre-specified text: `docs/preregistration/source_validity_criterion.md`.

* **V1 (primary):** permutation test of the complete nested S1 pipeline; treatment labels are
  permuted among putative plants (each keeps one label across sessions, preserving
  repeated-measures structure and per-session balance); 500 permutations for the ROI mean,
  200 for alternative representations; p = (1 + #null ≥ observed)/(1 + N).
* **V2 (secondary):** held-out-session balanced accuracy above chance in every session.
* Verdicts: V1 ∧ V2 → temporally valid; V1 only → weakly valid; ¬V1 → not established, and the
  corresponding cross-species result is "not interpretable as isolated species generalisation".
* Holm adjustment across the four source tests within a representation is reported alongside.

**Deviation (reported transparently):** the first operationalisation used bootstrap CIs of the
pooled S1 estimate. Acquisition-within-session resampling ignores that sessions are random
(anti-conservative) and a session-cluster bootstrap over 3 mallow sessions has only 10 distinct
resamples (degenerate). After this was diagnosed — and after those CIs had been seen — the
criterion was changed to the permutation test. Both versions are retained
(`outputs/tables/shift/source_validity_<rep>.csv` = superseded bootstrap version;
`outputs/tables/source_validity.csv` = permutation version).

## 5. Representations

All are per-acquisition deterministic summaries of that acquisition's own ROI pixels (no
cross-split information); the classifier pipeline is identical across them.

* **ROI mean** — published mean spectrum, SNV in pipeline (baseline); also without SNV
  (`dist_mean`) and as the mean of per-pixel-SNV spectra (`pixsnv_mean`).
* **Spectral distributions** per band: mean+SD (402 features), quantiles (median, P10, P25, P75,
  P90, IQR; 1,206), all eight statistics (1,608), and the same on per-pixel-SNV spectra.
* **Index distributions** — eight statistics of per-pixel NDVI(800,670), PRI(531,570), red-edge
  NDVI(800,720), WBI (R900/R970) and NDWI970 (40 features).
* **Morphology** (13) — log area, bounding box, aspect, extent, centroid, connected components,
  largest-component fraction, perimeter/area, compactness, solidity, elongation.
* **Texture** (36) — masked GLCM contrast, homogeneity, energy, correlation, relative local
  variance and entropy of green, red, red-edge, NIR, NDVI and WBI maps (per-image 2–98 %
  quantisation to 16 levels; GLCM pairs counted only when both pixels are in the ROI).
* **Fusions** — morphology+texture (49), distribution+spatial (1,657), mean+index
  distributions+spatial (290).
* **Pre-registered water probe** (`docs/preregistration/water_probe.md`) — WBI and NDWI970 on the
  mean spectrum and as ROI medians; not selected by target performance.
* **Learned models** — (A) PCA-patch CNN: spectral PCA (12 components) fitted on training
  acquisitions' pixels only, 11×11 patches, three convolutional layers; (B) spectral attention
  MIL: per-pixel SNV spectra + in-crop coordinates, shared MLP, gated attention pooling.
  Predictions aggregated per acquisition; early stopping on the chronologically last training
  session (≥3 training sessions) or 20 % of training acquisitions (otherwise — temporally leaky,
  reported as a limitation); 3 seeds; no architecture search.

## 6. External potato protocols (true plant IDs)

P0 random signature split (5-fold); P0w within-session plant CV; **P1** true-plant-grouped
7-fold (sessions shared); **P2** leave-one-session-out (plants recur); P3 forward (DAI 10→40,
10+40→70); **P4** unseen plant *and* unseen session; P4f forward + unseen plants. Inner model
selection uses the same grouping type as the outer protocol. Tasks: water deficit vs well
watered (balanced within every nematode cell) and the 10-way factorial label; VNIR and
VNIR+SWIR (block-wise SNV). Fixed-model sanity checks (no selection) test whether the temporal
collapse is a pipeline artefact.

## 7. Uncertainty and statistics

* **Weeds:** acquisitions resampled within test session (plant-level within one date;
  anti-conservative when sessions are pooled because unidentified plants recur) and, where
  ≥2 test sessions, a coarse session-cluster bootstrap. **Potato:** plant-cluster bootstrap.
  2,000 replicates unless stated.
* **Paired contrasts** resample identical rows for both arms.
* **Learned models:** seed spread (mean ± SD over 3 seeds) reported separately from bootstrap CIs.
* **Representation ablation:** 224 paired comparisons against the ROI mean, uncorrected; any
  single improvement is exploratory.
* **Label sensitivity:** headline representations re-run without the 12 disputed labels.

## 8. Descriptive analyses

* **Spectral variance partition** (`src/plant_stress/analysis/variance_partition.py`). Balanced designs allow
  an exact orthogonal decomposition of the Euclidean sum of squares of SNV spectra (bands
  z-scored; sensitivity without band scaling) — the R² of a Euclidean-distance PERMANOVA.
  Weeds per species: session × treatment (plant identity unknown, in the residual; restricted
  permutations of session within treatment and treatment within session, approximate because
  repeated plants are unidentified). Weeds shared dates: species × date × treatment, descriptive.
  Potato split-plot with true plant IDs: treatment (water × nematode) and plant-within-treatment
  between plants; session and session × treatment within plants; permutations of session within
  plant, water among plants within nematode cell (F against plant within treatment), and plant
  labels within treatment × session cells. Descriptive, non-causal: "session" bundles
  illumination, calibration, handling and development.
* **Per-session / per-class error analysis** (`src/plant_stress/analysis/error_analysis.py`) of the primary
  predictions: balanced accuracy with CI, macro-F1, confusion counts, and the share of predictions
  in the most-predicted class (collapse indicator) per held-out session (weeds S1/S5, potato
  P1/P2/P4), plus per-class recall under S0 → S1 → S5.
* **NIR treatment differences** (`src/plant_stress/analysis/eda.py`): treatment-minus-control reflectance
  averaged over 760–1000 nm per species, pooled and per session — descriptive only.

## 9. Analyses tried and not carried forward

Ran once under an earlier protocol that selected the best of seven model families on the test
folds, which makes their numbers optimistic by construction; none is reported as a result and
none is maintained in this repository: twelve preprocessing recipes (raw, SNV, MSC, L2,
Savitzky-Golay smoothing / 1st / 2nd derivative, detrending and combinations), band reduction to
50/20/10 bands (VIP, mutual information, coefficient stability), CORAL unsupervised domain
adaptation, random forest and histogram gradient boosting, and a wavelength-importance consensus.
None of them beat the ROI mean spectrum with SNV under a held-out-session split, which is why the
canonical pipeline is the simple one.

## 10. Reproducibility

Seed 20260914 (`configs/default.yaml`) throughout; all paths are derived from the repository root;
figures and main tables are built only from saved tables; `outputs/tables/key_numbers.csv` records
the source table and filter of every quoted number; `docs/SELF_AUDIT.md` re-checks split
disjointness, source-only selection, learned-model leakage, true plant grouping, number
traceability and stale paths from the saved artefacts. Full environment, commands and runtimes:
`docs/REPRODUCIBILITY.md`.

## 11. Known limits of the framework

* No true plant identity in the weeds data: plant-level leakage across sessions cannot be ruled
  out, and within-session bootstrap CIs cannot account for it.
* Two shared dates × 30 acquisitions per species-date: S2/S3 contrasts rest on 60 target
  acquisitions per direction.
* Inner LOSO selection over ≤4 sessions is unbiased with respect to the test data but noisy.
* Treatments may not be single-factor (article Table 2 vs prose); per-class physiology is
  interpreted cautiously.
