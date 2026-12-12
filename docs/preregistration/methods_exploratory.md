# Narrow method experiments: plan written before running (exploratory)

Written 2026-12-09, before any of the methods below was run on any dataset. The SHA-256 is
recorded in the private freeze log. **Every dataset used here has already been analysed and
inspected by us.** Results are therefore exploratory and cannot independently confirm anything.
No untouched units remain: maize DR was used in M-X, and every lettuce, potato and maize unit was
used in E1–E4. A positive result would need a new dataset to confirm it.

## Common setup
- Fixed model: StandardScaler + L2 logistic regression (C = 0.1, class_weight balanced).
  No grid, no tuning on test labels.
- Shift protocols (unseen domain):
  - Potato-NW P2 (session), VNIR;
  - Potato-CV Q2 (session), VNIR, K = 4, primary 47 plants;
  - Maize M-W (week block) and M-G (genotype), day ≥ 5;
  - Lettuce L-E spectra (growout), DAT 5 + 14.
- In-domain reference: the plant-grouped protocol of each dataset, run with the same methods, to
  show whether a method only trades in-domain accuracy for shift robustness.
- Comparison: paired against the baseline (SNV + fixed LR) on identical rows. Balanced accuracy,
  with plant/pot-cluster bootstrap stratified by held-out domain (2000 resamples).
- Success criterion (fixed now): the method improves shift-protocol balanced accuracy by
  ≥ 0.03, with the paired 95 % CI excluding 0, in at least two of the four datasets, and
  worsens none by more than 0.03. Anything else is reported as a negative or inconclusive
  result.

## Methods

**M1 — First derivative.**
- Hypothesis: session/illumination differences are partly additive or slowly varying across
  wavelengths; a derivative removes them beyond what SNV removes.
- Protocol: Savitzky–Golay first derivative (window 11, polynomial order 2) on the SNV spectra.
  The transform is per row, so it is stateless and leak-free.

**M2 — Source-only session-consistent band selection.**
- Hypothesis: some bands' treatment association changes sign between sessions or domains, and
  excluding them improves transfer.
- Protocol: inside each training fold, compute per training domain the standardised WD − WW
  difference of every band. Keep bands whose sign is the same in all training domains. Rank them
  by the minimum absolute difference across training domains and keep the top 20. Uses training
  labels only. For L-E the training domains are the 2 training growouts; for M-G the 7 training
  genotypes.

**M3 — Per-domain robust standardisation (uses UNLABELLED target data).**
- Hypothesis: a shift in feature location and scale per domain drives the failure; centring
  each domain on its own median and scaling by its IQR removes it.
- Protocol: features are robust-standardised within each domain (training domains and the test
  domain separately), using no labels.
- Deployment tier: requires a batch of unlabelled target data, and assumes a similar treatment
  prevalence across domains. This assumption is fragile and is stated with the result.

**M4 — Few-shot intercept recalibration (uses 3 LABELLED target units per class).**
- Hypothesis: the failures are partly threshold shifts, so moving the intercept alone, with the
  ranking unchanged, recovers accuracy.
- Protocol: sample 3 units per class from the test domain (seeded; 20 repeats). Shift the
  logistic intercept so that the mean logit of those 6 units' predictions is centred between the
  class means. Evaluate on the remaining test units. The baseline is evaluated on the same
  remaining units.
- Deployment tier: few-shot labelled target. This is the R6 idea, with an intercept-only
  adjustment instead of refitting.

## Interpretation rules
- If no method meets the criterion, the contribution is described as an empirical and
  diagnostic evaluation framework, not a method.
- M3 and M4 use target information. They are never compared with source-only results without
  that label.
- Exploratory status is stated in every table caption.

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

**Affected:** Potato-NW, Potato-CV, maize week-block and every in-domain protocol (units recur
across domains). Maize genotype and lettuce growout are nested and unchanged. The verdicts against
the success criterion were re-checked with the corrected intervals.
