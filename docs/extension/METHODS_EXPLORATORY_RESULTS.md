# Narrow method experiments M1–M4: results (EXPLORATORY)

- **Plan:** [`../preregistration/methods_exploratory.md`](../preregistration/methods_exploratory.md),
  frozen (SHA-256 in the private log) before any method was run.
- **Code:** `src/plant_stress/evaluation/methods_exploratory.py`.
- **Tables:** `outputs/tables/methods_exploratory/`.

Every dataset was inspected before these runs, so none of the results below is a confirmation.

**Setup.** Fixed StandardScaler + L2 logistic regression (C = 0.1, balanced). Paired difference
against the SNV baseline on identical rows. 95 % CIs from a unit-cluster bootstrap (2000
resamples). **Corrected 2026-12-10:** where units recur across domains (Potato-NW and Potato-CV
sessions, maize week blocks, and every in-domain protocol), each unit is now resampled whole
across all domains. Stratification by domain is kept only where units are nested in domains
(maize genotypes, lettuce growouts). The intervals are conditional on the observed domains and
the saved predictions. Baseline accuracies differ slightly from the canonical nested results
because there is no model selection.

**Deployment tiers differ between methods.** M1 and M2 are **source-only** (D0): nothing from the
target domain is used. M3 is **not** source-only domain generalisation: it standardises each
domain, including the target, with that domain's own median and IQR, so it needs an unlabelled
target batch (D1). M4 needs labelled target units (D3). The columns below are therefore not
comparable as "domain generalisation" methods.

**M2 band-selection behaviour** (`m2_selection_diagnostics.csv`). M2 keeps bands whose
standardised drought − control difference has the same sign in every training domain, then the
top 20 by the smallest |d|. If fewer than 20 bands are sign-consistent, only those are kept; if
none are, it falls back to the 20 bands with the largest mean |d|. The fallback was never
triggered. Fewer than 20 bands were kept in all 5 Potato-CV Q1 folds and 3 of 5 Q2 folds (6–11
sign-consistent bands; Potato-CV has 4–5 training sessions). In all other folds 21–116 bands were
sign-consistent, so exactly 20 were kept.

## Source-only and unlabelled-target methods (shift protocols)

| Dataset, protocol | Baseline | M1 derivative | M2 session-consistent bands | M3 per-domain robust standardisation (unlabelled target, D1) |
|---|---|---|---|---|
| Potato-NW P2 session | 0.419 | −0.010 (−0.068, 0.050) | +0.052 (−0.005, 0.109) | +0.057 (−0.017, 0.135) |
| Potato-CV Q2 session | 0.541 | −0.026 (−0.079, 0.025) | +0.053 (0.009, 0.103) | +0.046 (−0.010, 0.102) |
| Maize M-W week block | 0.738 | +0.003 (−0.018, 0.024) | **−0.103** (−0.133, −0.073) | +0.001 (−0.027, 0.029) |
| Maize M-G genotype | 0.765 | −0.010 (−0.032, 0.011) | **−0.099** (−0.127, −0.075) | −0.005 (−0.044, 0.032) |
| Lettuce L-E growout | 0.719 | +0.047 (−0.020, 0.118) | **−0.118** (−0.194, −0.049) | +0.091 (0.000, 0.187) |

In-domain references (plant-grouped):
- M2 costs 0.23 in Potato-NW P1, 0.11 in maize M-P and 0.12 in lettuce L-R.
- M1 and M3 change in-domain accuracy by −0.005 to +0.045, with no CI excluding 0.

## Few-shot intercept recalibration (M4; 3 labelled target units per class, D3)

Mean change over 20 random shot draws, scored on the remaining target units. The interval is the
spread over shot draws (2.5–97.5 %): it describes **variation over which calibration units were
selected**, with the evaluated plants and the model fixed. It is not a confidence interval and
not a plant-level bootstrap, and it does not include sampling uncertainty in the evaluated plants.

| Dataset, protocol | Baseline (same rows) | Recalibrated | Δ (draw spread) |
|---|---|---|---|
| Potato-NW P2 | 0.419 | 0.379 | **−0.040** (−0.079, −0.007) |
| Potato-CV Q2 | 0.541 | 0.586 | +0.045 (0.018, 0.071) |
| Maize M-W | 0.737 | 0.754 | +0.017 (−0.008, 0.034) |
| Maize M-G | 0.767 | 0.778 | +0.011 (−0.015, 0.029) |
| Lettuce L-E | 0.726 | 0.782 | +0.056 (0.019, 0.125) |

## Verdict against the frozen success criterion

(Re-checked with the corrected intervals on 2026-12-10; every verdict is unchanged. The maize
genotype and lettuce intervals did not change because their units are nested in domains.)

The criterion: an improvement of at least 0.03 with the CI excluding 0 in at least two of the
four datasets, and no dataset worse by more than 0.03.

- **M1 derivative: not met.** No CI excludes 0.
- **M2 session-consistent band selection: not met, and harmful.** It helps marginally in
  Potato-CV but loses 0.10–0.12 in maize and lettuce, and in-domain accuracy collapses.
  Restricting to 20 sign-consistent bands discards most of the signal.
- **M3 per-domain robust standardisation (D1, unlabelled target): not met.** The point gains in
  three datasets are +0.05 to +0.09, but no CI excludes 0 (the lettuce lower bound is exactly
  0.000). It needs an unlabelled target batch with similar class balance, so even
  a gain would not be a source-only domain-generalisation result.
- **M4 few-shot intercept recalibration: not met.** It helps where the ranking is retained
  (Potato-CV, lettuce) and **hurts where the ranking is reversed** (Potato-NW, −0.040), as
  expected: moving a threshold cannot repair an inverted ranking.

All four negative results are kept as reported. No further variants (other band counts,
derivative windows, normalisation statistics or shot numbers) were tried, and none will be tried
to find a favourable configuration.

**Consequence.** No method qualifies as a contribution. As fixed in the plan, the project's
contribution is described as an **empirical and diagnostic evaluation framework**
([EVALUATION_FRAMEWORK.md](EVALUATION_FRAMEWORK.md)). The one pattern worth carrying forward is
diagnostic, not a method: few-shot recalibration helps only in domains whose ranking survives.
This links the deployment tiers to the failure taxonomy. It would need new data to confirm.
