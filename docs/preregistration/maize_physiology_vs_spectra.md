# Extension A: physiology vs spectra across time in maize. Plan written before any modelling.

Written 2026-12-10, before any model was fitted to the maize gas-exchange data. The SHA-256 is
recorded in the private freeze log. **No classification or regression result on these
physiology rows has been computed or seen.**

**Status: pre-specified, but not independent data.** The spectra of the same pot-dates were used
in E4 (TF, M-W/M-G/M-P) and in the M-X/M1–M4 analyses (DR). Only the physiology has not been
modelled. The result is a pre-specified second test of the Potato-NW modality × protocol
interaction on a second species and laboratory. It is not a confirmation on untouched data.

## Question

Does the Potato-NW pattern hold in maize? There, spectra beat physiology under a plant-grouped
boundary, physiology beat spectra when a whole session was held out, and the interaction was
+0.333 (95 % CI 0.252–0.413, post-hoc).

## Data (verified 2026-12-10 without modelling)

Source: Zenodo 7807989, `TF_DR_env_phys_LWIR.txt` (225 LI-6400 rows) and the VNIR files used in E4.

| Set | Rows | Pots | Classes | Time structure | Physiology traits available |
|---|---|---|---|---|---|
| **TF-B104 (primary)**: experiment GRAND06 = TF, genotype B104 | 81 (74 with day after V5 ≥ 5) | 24 (12 control, 12 V5_severe) | control 36 / drought 38 (day ≥ 5) | 22 irregular dates; 1–8 measurements per pot; ISO weeks 14–21 | Photo, Cond, PhiPS2 (complete) |
| DR (secondary): experiment DROUGHT01 = DR | 144 | 26 (WW 5; WD_0.8 6, WD_1.0/1.4/1.6 5 each) | WW 25 / WD 119 | 6 fixed dates, all pots on each date (WW missing on the last) | Photo, Cond (PhiPS2 all missing; one Cond ≤ 0) |

Alignment checks:
- Every physiology row matches exactly one same-pot, same-day spectral record (TF: E4 `sample_id`
  = pot|date, 81/81; DR: 144/144).
- Treatment labels agree between files.
- LI-6400 and HSI timestamps on the matched day differ by ≤ 0.3 h (clock alignment not verified).
- Units are as in the readme (Photo µmol CO2 m⁻² s⁻¹, Cond mol H2O m⁻² s⁻¹, PhiPS2 unitless).
- The measured leaf (LicorLeaf, 3–19) and V stage vary between rows. They are recorded but not
  used as features.

Not verified: the meaning of the DR levels WD_0.8–1.6 (relative water targets in the article;
not used, because DR is analysed only as WW vs any WD).

## Features (fixed now)

- **Physiology:** [log Cond, Photo, PhiPS2] for TF; [log Cond, Photo] for DR. Cond is floored at
  0.005 before the log (the E1 rule; affects one DR row).
- **Spectra:** the E4 VNIR SNV pot-date spectrum of the same pot and date (`load_maize`).
- **Dimension control:** spectra reduced to 3 (TF) or 2 (DR) dimensions by PCA fitted inside
  each training fold.

## Model (fixed now)

StandardScaler + L2 logistic regression (C = 0.1, class_weight balanced) for every feature set.
No model selection.

## Protocols

TF-B104, day after V5 ≥ 5 (74 rows, 24 pots):
- **T1 pot-grouped:** StratifiedGroupKFold(4) on pots, stratified by treatment, seed 20260914.
- **T2 unseen time block:** leave one time block out, with blocks fixed now from ISO week, not
  from results:
  - early = weeks 14–16 (33 rows);
  - mid = weeks 17–18 (28 rows);
  - late = weeks 19–21 (13 rows).

  Pots recur across blocks, as plants recurred across sessions in Potato-NW.

DR (secondary, 144 rows, 26 pots):
- **R1 pot-grouped:** StratifiedGroupKFold(5) on pots.
- **R2 unseen date:** leave one of the 6 dates out. On the last date WW is absent, so balanced
  accuracy is computed over the pooled predictions only.

## Primary estimand and decision rule (fixed now)

Primary (TF-B104):

I = (bacc_phys(T2) − bacc_spec(T2)) − (bacc_phys(T1) − bacc_spec(T1)).

The two protocols' predictions are on the same 74 rows. The 95 % CI comes from a 5,000-resample
pot-cluster bootstrap: each drawn pot contributes all its rows in all four arms. This is the code
path of `interaction_modality_by_protocol()`, generalised.

- **Replicated:** I > 0 and the CI excludes 0.
- **Opposite:** I < 0 and the CI excludes 0.
- **Inconclusive:** the CI includes 0. This is the expected outcome if the effect is small: with 24
  pots, the CI half-width is likely about 0.10–0.20. That is a rough expectation from the
  Potato-NW interval scaled by pot count, **not a power analysis**.

Secondary results are reported, never promoted to primary:
- marginal accuracies with CIs;
- the PCA-k dimension control;
- per-block accuracies;
- AUC;
- DR R1/R2 and its interaction.

Intervals are conditional on the observed blocks or dates and the fixed out-of-fold predictions.

## Checks before reading any metric

- Every row predicted once per protocol.
- Pots disjoint between training and test in T1/R1.
- Each T2/R2 test fold is exactly one block or date.
- Identical row sets across the four arms.

## What will not be done

No other traits, models, block definitions or day thresholds will be tried. The result is reported
whatever it is.

---

## Amendment A-1 (2026-12-10, written after the alignment audit and before any model was fitted)

The alignment audit (`outputs/tables/maize_physiology/alignment_audit.csv`) ran before any
prediction. It corrected four facts. The primary analysis is unchanged.

1. **Timing.**
   - The "≤ 0.3 h" gap holds for the image *nearest* the LI-6400 measurement: 0.17–0.29 h, with
     the LI-6400 always after the image.
   - On 37 of the 74 TF rows, the pot was imaged twice on that day, 0.2–8.0 h apart (median span
     1.4 h).
   - The frozen spectral feature (the E4 pot-date spectrum) averages both images. For those rows
     it therefore partly reflects canopy state hours before the gas-exchange measurement.
   - DR has one imaging time per pot-date (gap 0.13–0.24 h).
2. **Cond floor.** The 0.005 floor applies to 3 DR rows, not 1. The rule is unchanged.
3. **DR levels.** Verified from the physiology readme: WD_x is a drought treatment of
   x g H2O g⁻¹ dry soil starting at emergence. Every DR date is therefore post-treatment. DR is
   still analysed only as WW vs any WD.
4. **Design.**
   - 12 of 24 TF pots have 1–2 physiology rows (one early and one mid). 6 pots have 6–7.
   - The late block (13 rows) contains only 6 pots: 3 control and 3 drought.

**Added secondary sensitivity (fixed now):**
- **S-near:** the same rows, model and protocols, with the spectrum of the single image nearest
  the LI-6400 measurement. Per image: pixel-weighted mean reflectance, then SNV.
- Reported next to the primary result. It is never promoted to primary and has no decision rule.
