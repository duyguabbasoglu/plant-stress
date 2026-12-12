# Corrections after the independent review (2026-12-10)

An independent review recomputed all 26 headline values (all matched) and found no duplicate test
rows. It required the corrections below. This file lists every corrected claim, every changed
number and every modified file.

**Sources.**
- Pre-review tables: `outputs/tables/archive_pre_review_2026-12-10/`.
- Pre-review registry and pre-amendment plans: kept privately.
- Frozen plans: corrected only by appended, dated "Amendment R" sections; hashes are in the
  private freeze log.

## 1. Uncertainty estimation

### What was wrong

`boot_ci`, `paired_boot_diff`, `cluster_boot` (E1), `calibration.boot` and the methods contrasts
resampled units **within strata**. When the stratum was a session, week or domain in which the
same plant or pot recurs, each plant was drawn independently in every session. This broke the
repeated-measures cluster.

### Fix

`stats._resample_index` and the other resamplers now apply stratification **only if units are
nested in the strata** (`units_nested_in_strata`). Otherwise each drawn unit contributes all of its
rows in all sessions and domains.

- Nested cases keep the stratified bootstrap: maize pots within genotype, lettuce plants within
  growout, Weeds acquisitions within session.
- Point estimates are unchanged.
- Tests: `tests/test_consolidation.py::test_bootstrap_keeps_repeated_units_whole_across_strata`.

### Interpretation (added everywhere)

Intervals are conditional on the observed sessions, growouts or genotypes and on the fixed
out-of-fold predictions. They are **not** intervals for new sessions or experiments. With 3
potato sessions, 3 lettuce growouts and 8 maize genotypes, no inference to new domains is made.

### Maize p-values

The M1/M2 p-values were two-sided bootstrap tail proportions, which equalled 0. They are now from
a paired pot-level prediction-swap test, called a randomisation test at the time (`stats.paired_cluster_permutation`, 5,000 permutations, p
never 0), then Holm-corrected. CIs remain the primary evidence. The bootstrap tail proportion is
kept in the table as `boot_tail_le_0` and is not labelled a p-value.

### Changed intervals (95 %; point estimates unchanged)

| Result | Before | After |
|---|---|---|
| **E1 Potato-NW** physiology P0w / P1 / P2 | 0.611–0.740 / 0.605–0.733 / 0.575–0.700 | 0.616–0.736 / 0.607–0.733 / 0.581–0.695 |
| E1 spectral classifier H4, P2 | 0.408–0.545 | 0.430–0.518 |
| E1 A1 phys − spec, P0w | −0.324 to −0.174 | −0.314 to −0.181 |
| E1 A1 phys − spec, P1 | −0.252 to −0.093 | −0.257 to −0.083 |
| **E1 A1 phys − spec, P2** | +0.059 to +0.264 | **+0.090 to +0.237** |
| E1 AUC(pred log gsw) − AUC(spectral), P2 | −0.033 to 0.125 | −0.042 to 0.142 |
| E1 bacc transductive − inductive, P2 | −0.083 to 0.093 | −0.059 to 0.066 |
| E1 A2/A3 all traits, excluding DAI 40 | 0.571–0.714 | 0.592–0.696 |
| **E2 Potato-CV R1** (Q1 − Q2) | −0.052 to 0.065 | **−0.045 to 0.061** |
| E2 R2 (Q0 − Q1) | −0.038 to 0.103 | −0.041 to 0.110 |
| E2 R3 (Q2 − Q4) | −0.071 to 0.048 | −0.059 to 0.029 |
| E2 Q0w − Q2 | −0.053 to 0.108 | −0.040 to 0.096 |
| E2 R1, K = 2 / all 51 / VNIR+SWIR | −0.078–0.050 / −0.070–0.065 / −0.114–0.028 | −0.077–0.058 / −0.066–0.059 / −0.105–0.022 |
| E2 marginal Q0 / Q1 / Q2 / C1 | 0.550–0.673 / 0.515–0.639 / 0.505–0.632 / 0.539–0.656 | 0.538–0.689 / 0.493–0.663 / 0.490–0.640 / 0.483–0.709 |
| Krka leave-one-out, R1 bounds | lo −0.080 to −0.016; hi 0.053 to 0.117 | lo −0.089 to −0.008; hi 0.057 to 0.122 (no CI excludes 0) |
| Methods, Potato-NW P2: M1 / M2 / M3 | (−0.078, 0.059) / (−0.015, 0.120) / (−0.011, 0.130) | (−0.068, 0.050) / (−0.005, 0.109) / (−0.017, 0.135) |
| Methods, Potato-CV Q2: M2 / M3 | (0.001, 0.105) / (−0.020, 0.111) | (0.009, 0.103) / (−0.010, 0.102) |
| Methods, maize M-W: M2 | (−0.133, −0.074) | (−0.133, −0.073) |
| Maize M1 / M2 p (Holm) | "< 0.001" (bootstrap tail = 0) | 0.0004 / 0.0004 (prediction-swap test, 5,000 permutations; unadjusted 0.0002 = 1/5,001, the minimum attainable) |
| E1 dimension-matched P2: physiology / PCA-3 / top-3 | 0.584–0.705 / 0.387–0.519 / 0.336–0.468 | 0.581–0.711 / 0.413–0.488 / 0.337–0.461 |
| Calibration slope, Potato-NW spectra P2 / physiology P2 | −0.48 to −0.16 / 0.69–1.46 | −0.45 to −0.19 / 0.73–1.50 |
| Calibration slope, Potato-CV Q1 / Q2 | 0.00–0.90 / −0.06 to 0.50 | −0.18 to 1.40 / −0.10 to 0.57 |
| Calibration slope, maize M-P | 1.05–1.51 | 1.01–1.61 |

**Unchanged** (units nested in strata):
- E4 maize CIs (pots within genotype);
- E3 lettuce CIs (plants within growout);
- methods maize M-G and lettuce;
- Weeds;
- deployment-tier draws (single held-out session);
- E1 H1 permutation tests;
- headline recompute CIs (already unstratified).

## 2. Registry and claim register

- **Weeds** (`OWN_WEEDS_DIB2026`): `true_plant_ids` was "yes". It is now "no". The article reports
  60 plants, but the released files carry no persistent plant identity.
- New columns:
  - `persistent_id_status` separates verified persistent IDs from reported unit counts.
  - `n_units_basis` records whether a unit count was counted in files or taken from the record.
  - `verification_detail` keeps the free-text evidence.
- `verification_status` now uses one vocabulary (DATASET_SEARCH.md).
- Display names changed to Potato-NW and Potato-CV. Historical IDs are kept as keys.
- **Claim 1** (row-level inflation) no longer cites Weeds S0 vs S1, which is a session boundary,
  not a plant boundary.
- Claims 3, 5, 6, 8, 11, 12, 13 and 17 were reworded in the project's working notes.

## 3. Potato-NW modality × protocol interaction (new, post-hoc)

(Phys P2 − Spec P2) − (Phys P1 − Spec P1) = **+0.333**, 95 % CI **0.252 to 0.413**.

- Estimated on 210 identical aligned rows with 5,000 plant-cluster resamples across sessions,
  using the project's own code (`interaction_modality_by_protocol`).
- The review obtained +0.3333 (0.254–0.411).
- Labelled post-hoc and conditional on the experiment and the saved predictions.
- E1 text: the DAI 40 effect is "much weaker and not statistically detectable after Holm", not
  "no detectable effect". Dimension matching is described as ruling out a pure feature-count
  explanation, not as establishing equal capacity or a mechanism. Figure C3 shows the interaction.

## 4. Potato-CV

- Withdrawn: "a session gap can be at most Q1 − 0.5". Balanced accuracy can fall below chance.
- Withdrawn: "excludes gaps above about 0.065" as a detectability threshold. The CI bound is not a
  minimum detectable effect; no power analysis was done.
- Now stated: a Potato-NW-sized effect was not reproduced and is excluded by the interval; small
  effects remain compatible with the data.
- D1: 40 tiles do not establish equivalence with a full-tile evaluation.
- Experiment years: Potato-NW 2021, Potato-CV images 2022. The "2021 experiment / 2024
  experiment" wording in E2 is fixed.

## 5. Lettuce

- DAT 0 is **treatment onset**, not verified pre-treatment. This is updated in E3, figures C2 and
  C6, the framework and the working notes.
- The restricted permutation is nearly degenerate (11 % of rows in mixed strata). Its
  non-significance no longer supports "fully explained by record structure".
- Conclusion now used: **treatment and record structure cannot be reliably separated.**
- New: metadata-only vs spectra under identical folds, including growout held out
  (`lettuce_metadata_vs_spectra.csv`). Metadata only gives 0.67–0.73 with a growout held out and
  0.72–0.80 with stratified folds.
- Omics: an accuracy difference is no longer read as a more transferable biological signal.
  Upstream author preprocessing (RNA transform and 5,000-row selection unstated; Metabolon median
  normalisation; unknown batch correction) is documented separately from our training-fold-only
  preprocessing.

## 6. Calibration terminology

- "Prevalence shift" is split into separate tags:
  - actual source → target prevalence change (new column `prev_change_source_to_target`);
  - predicted-positive-rate discrepancy (`pred_rate_discrepancy`);
  - calibration-in-the-large offset;
  - slope (reported, not tagged);
  - ranking;
  - threshold instability.
- A predicted-vs-true prevalence gap is no longer called a prevalence shift.
- "Physiology is the only well-calibrated case" is qualified (CALIBRATION_RANKING.md).
- CIs were recomputed with unit clustering.

## 7. Methods

- M2 fallback behaviour documented (never triggered; fewer than 20 bands in all Potato-CV Q1 folds
  and 3 of 5 Q2 folds).
- M3 relabelled as unlabelled-target normalisation (D1), not source-only domain generalisation.
- M4 intervals described as variation over calibration-set selection.
- All four negative results kept; no new variants tried.

## 8. Framework

- Interpretation rules revised for A3, A4, A6, B1, B2, B3, C2, C3 and the failure taxonomy.
- Evidence categories added.
- Stated that the development datasets are not prospective validation.

## 9. Not changed

- No model was refitted for the corrections. The exceptions are Krka leave-one-out and the
  dimension-matched check, which refit by design, and the calibration summaries, which recompute
  from saved probabilities.
- No new dataset was modelled.
- Two extension plans were written and frozen before any modelling or download
  (`docs/preregistration/maize_physiology_vs_spectra.md`,
  `docs/preregistration/prospective_checklist_test.md`).

## 10. Modified files

Public (untracked or modified in the working tree; nothing staged):

- Code
  - `src/plant_stress/evaluation/stats.py`: `units_nested_in_strata`, unit-whole resampling,
    `paired_cluster_permutation`.
  - `src/plant_stress/evaluation/potato_physiology.py`: cluster fix, `resummarise`,
    `interaction_modality_by_protocol`.
  - `src/plant_stress/evaluation/calibration.py`: cluster fix, source prevalence, new tags.
  - `src/plant_stress/evaluation/maize_vib.py`: randomisation-test p-values.
  - `src/plant_stress/evaluation/methods_exploratory.py`: `resummarise`.
  - `src/plant_stress/evaluation/consolidation.py`: `lettuce_metadata_vs_spectra`.
  - `src/plant_stress/reporting/consolidation_figures.py`: C2, C3, C5, C6 wording.
  - `scripts/11_consolidation.py`: `review` stage.
  - `tests/test_consolidation.py`: two new tests, one updated expectation.
- Tables: `outputs/tables/{potato_physiology, potato2021, maize_vib, calibration,
  methods_exploratory, consolidation}/` recomputed; new
  `potato_physiology/posthoc_interaction_modality_by_protocol.csv`,
  `consolidation/lettuce_metadata_vs_spectra.csv`,
  `methods_exploratory/m2_selection_diagnostics.csv`; archive
  `outputs/tables/archive_pre_review_2026-12-10/`.
- Figures: `outputs/figures/consolidation/figC1–C6` re-rendered.
- Docs: `docs/extension/` — DATASET_SEARCH, dataset_registry.csv, E1, E2, E3, E4,
  EVALUATION_FRAMEWORK, CALIBRATION_RANKING, METHODS_EXPLORATORY_RESULTS, this file.
- Plans: Amendment R appended to `docs/preregistration/{potato_physiology, potato2021_replication,
  lettuce_multiomics, maize_vib_independent_lab, methods_exploratory}.md`; new frozen plans
  `maize_physiology_vs_spectra.md` and `prospective_checklist_test.md`.
- `README.md`: review stage, corrections paragraph, plans listed as not run.

Working notes outside this repository were updated in the same way.
