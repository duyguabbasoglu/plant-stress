# Ranking, threshold and calibration under distribution shift (consolidation Phase 5)

> **Update 2026-12-10.**
> - **E5 maize TF-B104, unseen time block:** spectra predicted one class in 2 of 3 blocks (all drought early, all control late); physiology kept its ranking in every block (AUC 0.69–0.88) but not its threshold (11–70 % predicted drought).
> - **E6 sugar beet, leave-one-day-out:** ranking retained on all 11 days, CITL offset on 9, predicted-rate discrepancy on 4, threshold instability on 2, no actual prevalence change; pooled slope 0.81, CITL +1.0.
>
> Both fit the per-domain taxonomy below and do not support a general "ranking transfers, threshold does not" rule.

- **Code:** `src/plant_stress/evaluation/calibration.py`.
- **Tables:** `outputs/tables/calibration/`.
- **Figure:** `outputs/figures/consolidation/figC4_ranking_calibration.png`.

**Why a refit.** The canonical predictions come from a nested 15-configuration grid whose
scores are not probabilities, and the lettuce runs saved no scores. A single fixed probabilistic
model is therefore fitted on the source rows only, with no tuning on test labels:
StandardScaler + L2 logistic regression, C = 0.1, unweighted. Its accuracies differ slightly
from the canonical ones, which remain the reference.

**Classification rules.** These were fixed in the module docstring before the summary was run,
and revised on 2026-12-10 after an independent review. The rule then called "prevalence shift"
measured the gap between the share predicted positive and the true target prevalence. That is a
**predicted-positive-rate discrepancy**, not evidence that prevalence changed. Each held-out
domain now gets separate tags (thresholds unchanged):
- **ranking:** retained, none or reversed;
- **threshold instability:** needs target labels;
- **actual source → target prevalence change:** |Δ| ≥ 0.20;
- **predicted-positive-rate discrepancy:** ≥ 0.20;
- **calibration-in-the-large offset:** |CITL| > 0.5.

The calibration slope is reported with its CI. CIs keep each plant or pot whole across the
domains in which it recurs, and are conditional on the observed domains.
The "oracle" threshold maximises balanced accuracy on the test domain's own labels. It is
**target-informed** and serves only as a diagnostic of how much a threshold change could recover.

## Pooled over held-out domains (95 % unit-cluster bootstrap CIs)

| Dataset, protocol | AUC | bacc at p = 0.5 | Oracle bacc (target-informed) | Brier | Calibration slope (CI) | Calibration-in-the-large | Predicted share / true target share (a discrepancy, not a prevalence change) |
|---|---|---|---|---|---|---|---|
| Potato-NW spectra, P1 | 0.908 | 0.805 | 0.824 | 0.138 | 2.11 (1.68–2.89) | −0.01 | 0.51 / 0.50 |
| Potato-NW spectra, **P2** | **0.354** (0.29–0.42) | 0.419 | 0.510 | 0.409 | **−0.31** (−0.45 to −0.19) | −1.21 | 0.75 / 0.50 |
| Potato-NW physiology, P1 | 0.737 | 0.671 | 0.714 | 0.206 | 1.13 (0.78–1.63) | 0.00 | 0.47 / 0.50 |
| Potato-NW physiology, **P2** | 0.735 (0.67–0.80) | 0.648 | 0.719 | 0.209 | 1.04 (0.73–1.50) | −0.08 | 0.55 / 0.50 |
| Potato-CV, Q1 | 0.629 | 0.600 | 0.619 | 0.245 | 0.34 (−0.18 to 1.40) | 0.03 | 0.52 / 0.49 |
| Potato-CV, Q2 | 0.576 (0.49–0.66) | 0.541 | 0.591 | 0.267 | 0.21 (−0.10 to 0.57) | 0.07 | 0.52 / 0.49 |
| Potato-CV, C1 cultivar | 0.618 | 0.580 | 0.618 | 0.254 | 0.26 (−0.16 to 0.94) | 0.04 | 0.55 / 0.49 |
| Maize, M-P | 0.859 | 0.778 | 0.782 | 0.158 | 1.27 (1.01–1.61) | −0.01 | 0.53 / 0.52 |
| Maize, M-W | 0.805 | 0.735 | 0.743 | 0.181 | 0.94 (0.77–1.13) | −0.06 | 0.55 / 0.52 |
| Maize, M-G | 0.830 | 0.766 | 0.770 | 0.170 | 0.97 (0.77–1.22) | −0.02 | 0.53 / 0.52 |
| Maize, **M-X TF→DR** | 0.695 (0.599–0.786) | 0.677 | 0.707 | 0.289 | 0.22 (0.06–0.76) | **+2.31** | **0.42 / 0.85** |
| Lettuce spectra, L-R | 0.882 | 0.807 | 0.833 | 0.141 | 0.99 | 0.03 | 0.47 / 0.53 |
| Lettuce spectra, L-E | 0.806 | 0.719 | 0.759 | 0.183 | 0.67 (0.44–1.07) | 0.17 | 0.46 / 0.53 |
| Lettuce metabolome, L-E | 0.938 | 0.876 | 0.907 | 0.095 | 0.77 | 0.83 | 0.46 / 0.53 |
| Lettuce RNA, L-E | 0.962 | 0.904 | 0.913 | 0.074 | 1.17 | 0.33 | 0.49 / 0.53 |

Slopes above 1 within a domain (Potato-NW P1, maize M-P) reflect L2 shrinkage (C = 0.1), which
makes the model under-confident. Slopes should therefore be compared with the in-domain row of
the same dataset, not with 1 alone.

## Per held-out domain (`calibration_per_domain.csv`)

Abbreviations: **RR** ranking retained, **NR** no ranking, **REV** reversal, **TI** threshold
instability, **PRD** predicted-positive-rate discrepancy, **APC** actual prevalence change
(source → target), **CITL** calibration-in-the-large offset.

| Dataset, shift | Domains | Tags |
|---|---|---|
| Potato-NW spectra, session | DAI 10, 40, 70 | **REV** + PRD (90 % predicted drought) + CITL; NR + PRD + CITL; **REV** + CITL |
| Potato-NW physiology, session | DAI 10, 40, 70 | RR; NR (the weak-contrast session); RR |
| Potato-CV, session | S1–S5 | NR in S1–S4 (S1, S3 also PRD 17 % / 83 % and CITL; S4 CITL); S5 RR + TI + PRD |
| Potato-CV, cultivar | KK, KS | RR + PRD (75 %); NR + PRD (23 %) + CITL |
| Maize, week block | 9 blocks | RR in all 9. Week 14: TI + PRD + CITL; weeks 15, 19: PRD + CITL; week 18: CITL; week 22: APC (51 % → 75 %) + CITL |
| Maize, genotype | 8 inbreds | RR in all 8. TX303: PRD (19 %) + CITL; W153R: TI + PRD (83 %) + CITL; NC358: CITL |
| Maize, TF → DR | DR | RR (AUC 0.69) + **APC (52 % → 85 %)** + PRD (42 % predicted vs 85 % true) + CITL (+2.3) |
| Lettuce spectra, growout | exp 7, 8, 9 | RR + TI; NR + PRD + CITL; RR + TI + CITL |
| Lettuce metabolome, growout | exp 7, 8, 9 | RR + CITL; RR + TI + PRD + CITL; RR + CITL |
| Lettuce RNA, growout | exp 7, 8, 9 | RR; RR + CITL; RR |

An actual prevalence change of ≥ 0.20 occurs only in maize TF → DR and maize week 22. Everywhere
else the treatment design keeps target prevalence close to the source (Δ ≤ 0.16), so the
predicted-rate discrepancies there reflect a shifted score distribution, not a prevalence change.

## Challenge to "ranking transfers, threshold does not"

The statement is **not a general result** and is withdrawn as a summary. The failures fall
into at least three different types:

1. **Reversal (Potato-NW spectra).** In two of three unseen sessions the ranking is inverted
   (AUC 0.24 and 0.30, CIs below 0.5) and the pooled calibration slope is negative. No threshold
   or recalibration can repair this. Few-shot intercept recalibration made it worse (M4, −0.040).
2. **No reliable ranking (Potato-CV sessions, KS cultivar, lettuce growout 8).** Per-domain AUC
   CIs include 0.5, and predicted prevalence swings from 17 % to 83 %. With 47 plants per
   session the CIs are wide, so "no detectable ranking" is the accurate statement.
3. **Ranking retained, with threshold instability and/or a predicted-positive-rate discrepancy
   (maize M-X; maize TX303/W153R; Potato-CV KK; lettuce growouts 7 and 9).** This is the pattern
   the original statement described. Maize TF → DR keeps AUC 0.69 while predicting 42 % drought
   among 85 % drought plants (calibration-in-the-large +2.3). It is the only domain that also has
   a large actual prevalence change (52 % → 85 %).

**Physiology in Potato-NW is well calibrated in pooled terms across sessions** (slope 1.04, CI
0.73–1.50; CITL −0.08). It is **not uniquely** so: maize M-W and M-G (slopes 0.94 and 0.97, CIs
including 1, CITL ≈ 0) and lettuce RNA (1.17, CI 0.89–2.07) are also compatible with good pooled
calibration. Per session, physiology has CITL between −0.38 and +0.44, and DAI 40 (weak
physiological contrast) has no ranking. Wide CIs with 70 plants mean "compatible with slope 1",
not "shown to be calibrated".

**Actual prevalence change confounds the threshold story only where it exists.** In M-X the
target prevalence (85 % drought) differs from training (52 %), so part of the "threshold failure"
there may be a prevalence change rather than a change in the class-conditional spectra; the two
cannot be separated without target labels. In the other domains prevalence barely changes, and a
predicted-vs-true discrepancy is not evidence of prevalence shift.

## Limitations

- The fixed model is not the canonical model. The canonical scores, which come from SVMs and
  PLS-DA, show the same orientation in the cases checked (Potato-NW DAI 10, maize M-X, E4 day 0).
- Reliability diagrams with 30–200 rows per protocol are noisy (10 quantile bins). Slopes and
  intercepts carry the inference.
- Thresholds of 0.10 (threshold instability), 0.20 (prevalence change and predicted-rate discrepancy) and 0.5 (CITL) are conventions.
