# E5: Physiology vs spectra across time in maize (Extension A)

**Status:** pre-specified matched-modality analysis of an **existing** dataset (Zenodo 7807989,
CC BY 4.0).
- Plan: [../preregistration/maize_physiology_vs_spectra.md](../preregistration/maize_physiology_vs_spectra.md)
  (frozen 2026-12-09T21:57Z; Amendment A-1 frozen after the alignment audit and before any model
  fit; both hashes are in the private freeze log).
- The spectra of these pot-dates were analysed before (E4, M-X). Only the LI-6400 physiology is
  new to the project.
- This is therefore a second, pre-specified test of the Potato-NW modality × protocol
  interaction on another species and laboratory. It is **not** a confirmation on untouched data.

Code: `src/plant_stress/evaluation/maize_physiology.py`, `scripts/14_maize_physiology.py`.
Tables: `outputs/tables/maize_physiology/`.
Figure: `outputs/figures/consolidation/figE5_maize_interaction.png`.
Tests: `tests/test_maize_physiology.py`.

## Question

Potato-NW (post-hoc):
- Spectra beat physiology under a plant-grouped boundary.
- Physiology beat spectra when a session was held out.
- Interaction (phys − spec)[held out] − (phys − spec)[grouped] = **+0.333** (95 % CI 0.252–0.413).

Does the same pattern appear in maize, where the held-out domain is a time block?

## Alignment audit (run before any model)

`alignment_audit.csv`, `tf_block_class_counts.csv`, `tf_pot_by_block.csv`, `dr_date_level_counts.csv`.

| | TF-B104 (primary) | DR (secondary) |
|---|---|---|
| Physiology rows in file | 81 | 144 |
| Matched to a same-pot, same-day spectrum | 81 / 81 | 144 / 144 |
| Analysed rows | 74 (day after V5 ≥ 5) | 144 |
| Pots (control / drought) | 24 (12 / 12) | 26 (5 / 21) |
| Rows (control / drought) | 36 / 38 | 25 / 119 |
| Rows per pot | 1–7 | 2–6 |
| Missing traits | 0 | 0 |
| Cond at the 0.005 floor | 0 | 3 |
| Treatment labels agree between files | yes | yes |
| LI-6400 after the nearest image | 0.17–0.29 h | 0.13–0.24 h |
| Pot-dates with two images that day | 37 of 74 (0.2–8.0 h apart) | none |

**The 74 rows are not 74 biological replicates.**
- 12 of the 24 TF pots contribute only 1–2 rows (one early, one mid). Six pots contribute 6–7.
- The late block holds 13 rows from only 6 pots (3 control, 3 drought).
- All uncertainty is therefore computed over pots.

**Timing.**
- The frozen spectral feature is the E4 pot-date spectrum. On 37 rows it averages a morning and
  an afternoon image.
- Amendment A-1 added a secondary analysis that uses only the image nearest the gas-exchange
  measurement (S-near).

**TF and DR are kept separate:**
- TF: drought from V5, eight genotypes, B104 used here.
- DR: drought from emergence at four soil-water levels, B104 only, 6 fixed dates.

**Missingness and exclusions.**
- TF: the 7 rows before day 5 were excluded by the frozen plan.
- DR: no exclusions. The well-watered pots are absent on the last date (5 pots × 1 date), so that
  date has only drought rows.

## Results (fixed L2 logistic regression, no model selection; identical rows in every arm)

### TF-B104, primary

Balanced accuracy with 95 % pot-cluster CI (5,000 resamples; each pot with all its rows in all
arms):

| Features | T1 pot-grouped | T2 unseen time block | AUC T1 / T2 |
|---|---|---|---|
| Physiology (log Cond, Photo, PhiPS2) | **0.703** (0.601–0.794) | **0.663** (0.578–0.751) | 0.78 / 0.75 |
| Spectra (pot-date mean, frozen) | 0.621 (0.498–0.743) | 0.554 (0.499–0.601) | 0.62 / 0.55 |
| Spectra PCA-3 (dimension control) | 0.527 (0.450–0.591) | 0.526 (0.494–0.549) | 0.62 / 0.66 |
| Spectra, nearest image (A-1) | 0.569 (0.454–0.680) | 0.554 (0.499–0.601) | 0.57 / 0.52 |

| Estimand | Estimate | 95 % CI |
|---|---|---|
| **Primary interaction I** | **+0.027** | **−0.121 to +0.186** |
| I, spectra PCA-3 | −0.039 | −0.121 to +0.056 |
| I, nearest-image spectra | −0.026 | −0.161 to +0.118 |
| phys − spec, pot-grouped | +0.082 | −0.112 to +0.261 |
| phys − spec, unseen time block | +0.109 | +0.016 to +0.225 |
| Time-boundary loss, physiology | +0.040 | −0.019 to +0.087 |
| Time-boundary loss, spectra | +0.067 | −0.070 to +0.200 |

**Pre-specified decision for the primary: inconclusive (the CI includes 0).**

Per held-out block (`per_domain_TF.csv`; balanced accuracy, AUC, share predicted drought):

| Block (rows, pots, control/drought) | Physiology | Spectra |
|---|---|---|
| early wk 14–16 (33, 24, 16/17) | 0.75, AUC 0.88, 70 % | 0.50, AUC 0.68, **100 %** |
| mid wk 17–18 (28, 22, 14/14) | 0.54, AUC 0.86, 11 % | 0.64, AUC 0.47, 14 % |
| late wk 19–21 (13, 6, 6/7) | 0.68, AUC 0.69, 69 % | 0.50, AUC 0.50, **0 %** |

- The spectral classifier predicts a single class in two of the three held-out blocks: all
  drought (early) and all control (late). That is a threshold/predicted-rate failure under the
  time boundary.
- Physiology keeps its ranking in every block (AUC 0.69–0.88), but its threshold varies (11–70 %
  predicted drought with about 50 % true).
- Pooled calibration-in-the-large is close to 0 for all arms (−0.05 to +0.31). With 74 rows a
  calibration slope is not reported.

### DR, secondary (dates held out)

| Features | R1 pot-grouped | R2 unseen date |
|---|---|---|
| Physiology (log Cond, Photo) | 0.623 (0.455–0.775) | 0.619 (0.473–0.745) |
| Spectra | 0.654 (0.559–0.752) | 0.675 (0.608–0.732) |
| Spectra PCA-2 | 0.528 (0.463–0.585) | 0.318 (0.238–0.402) |

- Interaction I = −0.024 (−0.089 to +0.033): inconclusive, opposite sign to Potato-NW.
- The PCA-2 interaction (+0.206, 0.121–0.282) comes entirely from PCA-2 spectra **reversing**
  under unseen dates (AUC 0.26), not from better physiology. It is reported but not interpreted
  as support.
- With 5 well-watered pots, every DR balanced accuracy rests on 25 control rows.

## Interpretation

| Question | Answer |
|---|---|
| Direction replicated? | **Not consistently.** The primary estimate is positive (+0.027), but both TF sensitivities and the DR estimate are negative. |
| Statistically detectable interaction? | **No.** Every primary and secondary CI that is not driven by a reversal includes 0. |
| Comparable in magnitude to Potato-NW? | **No.** +0.333 lies above the TF upper bound (0.186) and the DR upper bound (0.033). Conditional on these blocks and pots, an interaction as large as Potato-NW's is not compatible with the data. |
| Inconclusive because of sample size? | **For small or moderate interactions, yes.** The TF CI spans 0.31 with 24 pots and 3 blocks, so values between about −0.12 and +0.19 remain compatible. |
| Contradictory evidence? | **Partly, about the mechanism.** The Potato-NW pattern needs spectra to beat physiology within sessions. In maize TF, physiology was numerically better under both boundaries (+0.08 grouped, +0.11 held out), so there is no ranking reversal to replicate. |

**What can be said.**
- Under an unseen time block, measured physiology classified drought better than the frozen
  spectral model on the same maize pot-dates: +0.109, 95 % CI 0.016–0.225 (secondary,
  conditional, not multiplicity-corrected).
- The spectral model's failures across time were mainly threshold collapses (one class
  predicted).

**What cannot be said.**
- That the Potato-NW interaction replicates.
- That it is absent: a small interaction remains compatible.
- That physiology is generally more transferable.
- That the maize spectra are weak in general: with 74 training rows and no model selection,
  spectra here score far below the E4 results on 942 pot-dates (M-W 0.81). The comparison is
  modality-matched, not capacity-matched.

## Limitations

- The spectra were seen before (E4 and M-X). The physiology is new.
- 24 pots, 3 time blocks. Intervals are conditional on these blocks and the saved predictions,
  not on new experiments.
- The time blocks are fixed calendar groupings with unbalanced class counts per week; the late
  block has 6 pots.
- The measured leaf (LicorLeaf 6–19) and V stage vary between rows and are not modelled.
- The frozen spectral feature averages two images on half the rows. The nearest-image
  sensitivity does not change the conclusion.
- No model selection was done, by design. Better-tuned spectral models were not tried and will
  not be, to avoid result-dependent analysis.
