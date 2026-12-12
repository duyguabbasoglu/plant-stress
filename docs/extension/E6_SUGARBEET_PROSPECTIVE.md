# E6: Prospective test of the validity checklist on ADA 2025 sugar beet (Extension B)

**Status:** prospective. The dataset played no part in developing the checklist.
- Plan: [../preregistration/prospective_checklist_test.md](../preregistration/prospective_checklist_test.md).
  It was frozen before any download; Amendment B-1 was frozen before any drawn archive was
  downloaded. Hashes and UTC times are in the private freeze log.
- Data: osnaData 10.26249/FK2/PK9YDR (HSI) and 10.26249/FK2/C0HOBN (environment and metadata),
  CC BY 4.0. Raw data stay under `data/raw/` (git-ignored).
- Code: `src/plant_stress/data/sugarbeet.py`, `src/plant_stress/evaluation/sugarbeet.py`,
  `scripts/13_sugarbeet.py`, `tests/test_sugarbeet.py`. Post-review (2026-12-12):
  `evaluation/sugarbeet_reference.py`, `evaluation/sugarbeet_refaware.py`,
  `tests/test_sugarbeet_reference.py`.
- "Frozen" here means an internal freeze: plan hashes and UTC times in a private log. The plans
  were not registered with an independent, publicly timestamped registry.
- Tables: `outputs/tables/sugarbeet/`.

Figure: `outputs/figures/consolidation/figE6_sugarbeet_checklist.png`.

## Summary

The naive analysis gives balanced accuracy 0.87, which would read as "spectra detect water
deficit". The checklist changes that reading by its pre-specified rules.

> **Post-review correction (2026-12-12).** The plant-grouped folds used for B1 and the nuisance
> baselines group only by plant. Plants in one bed row share one gray-reference spectrum per run,
> so 79 of 209 pre-treatment and 99 of 264 stress-window test observations shared their exact
> reference with training observations (exact count, reproduced folds). A post-review
> sensitivity plan, frozen before any new model was fitted, re-evaluated everything with all
> observations of a bed row on one side of each split (section "Post-review: shared acquisition
> references"). **The pre-treatment separation survives this stronger boundary but is smaller:**
> 0.672 (row-cluster 95 % CI 0.605–0.722) instead of 0.749, a demonstrated reduction of +0.077
> (0.024–0.116). The plant-grouped values below are kept as the original prospective results.

- **B1 (primary): demonstrated failure of the naive interpretation.** On images taken *before*
  irrigation was stopped, the same pipeline predicts the future treatment group with balanced
  accuracy **0.749 (95 % CI 0.693–0.807)**, plant-grouped. The groups were separable before any
  deficit existed.
- **The gray reference alone predicts the future group better still: 0.846 (0.794–0.896) before
  treatment.** The reference is shared by a plant row within a run and is never shared across
  beds. The acquisition calibration channel therefore carries bed identity.
- A post-hoc check (labelled exploratory) removed the reference division from the extracted
  plant values: 0.772 (0.733–0.812). *Corrected 2026-12-12:* that check still used the plant mask
  computed from reference-corrected reflectance, so it was not fully reference-independent. It
  shows only that the separation persists when the reference division is removed from the
  extracted values while the corrected-image mask is retained. A post-review check with a mask
  computed without the reference (frozen Otsu rule on raw values) gives 0.755 plant-grouped and
  0.761 (row-cluster CI 0.697–0.829) bed-row grouped. The separation therefore does not depend on
  using the reference at any step. Its source is still not identified: bed-level illumination
  or exposure, pre-existing plant differences or background could each contribute, and the
  design cannot separate them.
- After subtracting each plant's own pre-treatment mean, the stress-window spectra still separate
  the groups: **B1-referenced 0.824 (0.682–0.949)**; 0.790 (row-cluster CI 0.591–0.912) bed-row
  grouped. Baseline subtraction preserves a **deficit-group-associated change** beyond the stable
  pre-existing difference. It does not identify a drought-specific causal signal: time-varying
  bed effects are not ruled out. They include acquisition (the reference alone reaches 0.949 in
  the stress window), soil drying, and W3-only leaf sampling.
- Measured turgor did not change until about 7 Sep (W3) and 8–11 Sep (W2). The per-day
  classifier was as accurate before treatment (0.75–0.88) as on 4–7 Sep (0.72–1.00).

## Results (24 plants, 8 per bed; 497 of 504 plant-days; fixed L2 LR; plant-cluster 95 % CI stratified by bed)

### A. Evaluation validity, stress window 4–14 Sep (264 rows)

| Boundary | Balanced accuracy | AUC |
|---|---|---|
| N0 random rows (naive) | 0.869 (0.790–0.932) | 0.93 |
| A plant-grouped | 0.855 (0.753–0.932) | 0.90 |
| B leave-one-day-out | 0.810 (0.739–0.872) | 0.87 |
| A2-D unseen plant + unseen day | 0.781 (0.690–0.858) | 0.83 |
| A2-F forward chronological (test 7–14 Sep, 192 rows) | 0.754 (0.676–0.820) | 0.76 |
| C deficit-bed held out (train W2 + half of W1, test W3 + other half; and reverse) | 0.759 (0.651–0.858) | 0.79 |

| Paired contrast (identical rows) | Δ | 95 % CI (plant-cluster) | Prediction-swap p (Holm, 2 tests) |
|---|---|---|---|
| P4: N0 − A (row-level inflation) | +0.014 | −0.009 to +0.040 | 0.50 (0.50) |
| P2: A − B (time boundary) | +0.046 | +0.006 to +0.080 | 0.12 (0.24) |
| A − C (unseen deficit bed) | +0.097 | +0.046 to +0.156 | — (descriptive) |

The p-values come from a paired **prediction-swap** test: the two protocols' out-of-fold
predictions are swapped plant by plant (5,000 swaps). It is not a treatment-randomisation test.
Labels and the bed assignment are never permuted, plants are assumed exchangeable, and dependence
between plants that share a row reference or a bed is not modelled. All intervals here are
plant-level: they describe uncertainty over these 24 plants, conditional on three beds (one
control bed). They contain no row-, acquisition- or bed-level uncertainty and support no
general biological treatment effect.

### B. Biological validity

| Check | Pre-treatment 25 Aug – 2 Sep (209 rows) | Stress window (264 rows) |
|---|---|---|
| **B1 spectra (plant pixels)** | **0.749 (0.693–0.807)** | 0.855 (0.753–0.932) |
| B1 post-hoc: reference division removed, corrected-image mask retained | 0.772 (0.733–0.812) | — |
| B6-ref gray reference only | **0.846 (0.794–0.896)** | 0.949 (0.923–0.972) |
| B6-bg background only (≥ 200 px; Amendment B-2) | 0.639 (0.559–0.715), 197 rows | 0.827 (0.752–0.932), 198 rows |
| B6-size canopy size only | 0.540 (0.474–0.603) | 0.861 (0.801–0.909) |
| B2-pos within-bed position only | 0.465 (0.256–0.661) | 0.594 (0.375–0.781) |
| B1-referenced (stress minus own pre-treatment mean) | — | 0.824 (0.682–0.949) |

- **B5, per-day plant-grouped classifier** (`development_per_day.csv`): 0.75–0.88 on every
  pre-treatment day (AUC 0.73–0.96); 0.72–1.00 on stress days; no upward trend through 4–7 Sep.
- **B4:** see section 2.

### C. Representation validity

- **C3 variance partition (median share per band, descriptive):**
  - pre-treatment: date 0.26, plant within bed 0.14, bed 0.04;
  - stress: date 0.43, plant within bed 0.07, bed 0.06.

  Bed explains little spectral variance, yet bed membership is predictable. A small but
  consistent difference is enough for a classifier.
- **Canopy size**: no detectable pre-treatment discrimination (0.54, CI includes 0.5; this does not
  show that canopy sizes were equal). It does discriminate
  in the stress window (0.86; median plant pixels W1 13,862 vs W2 7,132, W3 6,335). This is
  consistent with deficit-limited growth, but not separable from bed.
- **Thermal and other modalities:** not testable within the approved transfer.
- The turgor clips cover 2 of the 24 drawn plants, so no paired physiology-vs-spectra comparison
  is possible.

### D. Deployment validity (leave-one-day-out, source-only)

- Pooled: AUC 0.87, calibration slope 0.81, calibration-in-the-large +1.00.
- Per day (`calibration_per_day.csv`):
  - ranking retained on all 11 days;
  - CITL offset on 9 of 11 days;
  - predicted-positive-rate discrepancy on 4 days (5, 7, 8, 9 Sep; 21–46 % predicted vs 67 %);
  - threshold instability on 8 and 9 Sep;
  - no actual prevalence change (the design keeps it at 0.67).
- **Separation of information:**
  - source-only: leave-one-day-out;
  - unlabelled target-plant history: B1-referenced;
  - target-labelled: the oracle threshold, reported only as a diagnostic.

## Checklist statuses (pre-specified rules)

| Check | Status | Basis |
|---|---|---|
| A2 N0 vs A (row-level inflation) | **Supported** (inflation not detected; not proof of zero inflation) | CI −0.009 to +0.040 |
| A2 A vs B (time boundary) | **Inconclusive** | The CI rule is met (+0.006 to +0.080), but the multiplicity-corrected prediction-swap test is not (Holm p 0.24). The two pre-specified criteria disagree |
| A2 A vs C (unseen deficit bed) | **Failed** (boundary cost demonstrated) | +0.097 (0.046–0.156). C also changes which bed carries W3-only leaf sampling |
| A2-D, A2-F | Reported (descriptive) | 0.78 and 0.75 |
| **B1 pre-treatment control** | **Failed: demonstrated failure of the naive interpretation** | Lower bound 0.693 > 0.5 |
| B1-referenced | **Supported, with a stated residual confound** | Lower bound 0.682 > 0.5; a deficit-group-associated change, not a drought-specific causal signal; time-varying bed effects possible |
| B2-bed metadata | **Non-identifiable** (declared before data) | Bed = treatment |
| B2-pos | **Supported** (about chance) | CI includes 0.5 in both windows |
| B3 restricted permutation | **Not testable with the design** (declared) | Bed is pure |
| B4 label physiology | **Diagnostic warning** | No measured turgor change 3–6 Sep; W1 clips use different hardware |
| B5 development | **Diagnostic warning** | Pre-treatment per-day accuracy as high as on early stress days |
| B6-ref | **Diagnostic warning** (strong) | Pre-treatment 0.846 from the reference alone |
| B6-bg | **Diagnostic warning** | Pre-treatment 0.639 (lower bound 0.559) |
| B6-size | **Supported** (no detectable pre-treatment size discrimination; not proof of equal size) | CI includes 0.5 |
| C1 thermal / physiology vs spectra | **Not testable within the approved budget / not testable with the data** | Thermal not downloaded; clips on 2 drawn plants |
| C3 variance partition | Reported (descriptive) | Bed 4–6 % |
| D calibration | **Diagnostic warning** | Ranking retained every day; CITL and threshold unstable day to day |

## Prospective predictions (stated before download)

| Prediction | Outcome |
|---|---|
| P1 Pre-treatment separation exists | **Correct**: B1 lower bound 0.693 |
| P2 A time boundary costs accuracy | **Inconclusive** (partly met): the CI rule is met (+0.006 to +0.080); not significant by the Holm-adjusted prediction-swap test (0.24) |
| P3 A deficit signal survives plant referencing | **Correct**: lower bound 0.682, with the residual confound stated |
| P4 Naive N0 exceeds plant-grouped A | **Not confirmed**: inflation not detected, Δ +0.014 (−0.009 to +0.040); small inflation is not excluded |

**Informativeness (pre-specified):** at least one check (B1) changes the naive conclusion by its
rule, so the checklist was informative on this dataset. This is one prospective case study. It
does not establish general validity.

## What was known before modelling and what is new

- **Known from the documentation:**
  - treatment = bed (non-identifiable);
  - the reference shared per row and run;
  - neighbouring pots in view;
  - W3-only RWC sampling;
  - the clips and probes;
  - the authors' own report that spectral indices and leaf temperature differ between W1 and W2
    under deficit.
- **New from these analyses:**
  1. The future treatment group is predictable from pre-treatment images (0.75), at a level close
     to the stress-window accuracy (0.86).
  2. The gray-reference spectrum alone predicts the group (0.85 before treatment, 0.95 during
     stress). The calibration channel is bed-specific and changes over time.
  3. Removing the reference division from the extracted values does not remove the
     pre-treatment separation (0.77, post-hoc; corrected-image mask retained).
  4. Canopy size gives no detectable pre-treatment discrimination.
  5. A deficit-group-associated change survives plant referencing (0.82), with the stated
     residual confound.
  6. Row-level inflation was not detected (not excluded). An unseen deficit bed costs about 0.10. The time
     boundary gives an inconclusive small cost.
  7. Calibration is unstable day to day although ranking is retained.

**What cannot be concluded:**
- that the stress-window accuracy measures water deficit;
- that a specific sensor artefact causes the pre-treatment separation;
- that bed and treatment effects can be separated by any adjustment.

## Implementation notes and deviations (all recorded before checks ran)

- HTTP range reads are refused, so the subset is 8 plants per bed (Amendment B-1).
- Reference units were made consistent with the authors' reader (Amendment B-2), and B6-bg uses
  a background minimum of 200 px.
- One archive (W2_Q6) had a run without its JSON. Runs lacking either file are treated as absent
  and the next preferred hour is used (W3 used 16 h on 2 days).
- The 7 missing plant-days are all W2 pre-treatment (26–27 Aug).
- No cube fell below 200 plant pixels.
- **Post-hoc (after results, 2026-12-10):** the uncorrected-values check above.
- **Post-review (2026-12-12):** the shared-reference audit and reference-aware sensitivity
  analyses below, under a separately frozen plan. They are not part of the prospective plan.

## Limitations

- 24 of 216 plants (the transfer budget). CIs are conditional on these plants, three beds and
  these days, and cannot speak to other beds, seasons or sites.
- One control bed: all treatment contrasts are bed contrasts.
- W3-only destructive sampling and clips or probes on 3 drawn plants are nuisance structures that
  were not excluded (by plan).
- Thermal was not analysed. The physiology overlap with the drawn plants is minimal.
- The authors could clarify whether exposure was set per bed and how panel placement varied.
  No inquiry has been sent.


## 1. What was known before any model was fitted

This was learned from the documentation and metadata during eligibility screening and the design
audit. **None of it is a finding of the checklist.**

| Fact | Source | Consequence |
|---|---|---|
| Treatment = bed: W1 control; W2 and W3 deficit (irrigation off 3 Sep 11:00, resumed 15 Sep) | README | Bed and treatment are **perfectly confounded**. Their separate effects are **non-identifiable**, and no model or adjustment changes that |
| Imaging from 12 Aug (emergence), 5 runs a day | README, archive listing | A verified pre-treatment window (25 Aug – 2 Sep) exists, so B1 can be run |
| Plant ID = bed + grid position, one archive per plant, repeated runs per plant | Inventory, archive listing | Persistent plant identity; repeated measures handled by plant clusters |
| Gray reference shared by a plant row within a run | `docs/data_files.md` | A row- and run-level acquisition factor: checked by B6-ref |
| Neighbouring pots visible at the image edges | `docs/data_notes.md` | Central 128 × 128 window (frozen) |
| **Destructive RWC leaf sampling in W3 only** (63 of 72 W3 plants, one leaf each, 4 – 15 Sep) | RWC sheet | A W3-only canopy perturbation during the stress window; **7 of the 8 drawn W3 plants** were sampled (8 – 14 Sep) |
| Turgor clips on 21 plants (9 W2, 9 W3, 3 W1) from 2 Sep; W1 clips use a different read-out (analog vs multiplexed pins) | Sensor guide | Clips are visible objects on leaves; drawn plants with a clip: W1_Q6, W3_K4. Absolute turgor values are not comparable between W1 and W2/W3 |
| Soil-moisture probes in some W2 pots | Sensor guide | Drawn plant with a probe: W2_Q8 |
| The authors already reported W1-vs-W2 differences in NDVI, SIPI and leaf temperature (OLS, 3 – 14 Sep) | README | That spectral indices change under deficit was known. Classifier performance and the checklist checks were not |

`outputs/tables/sugarbeet/audit_instrumented_plants.csv` lists the clip, probe and RWC status of
every drawn plant. The plan excludes nothing on these grounds; they are reported as nuisance
structure.

## 2. B4 label physiology (descriptive, no model)

Median change in turgor-clip reading since 2 Sep (14–16 h; higher = lower turgor). Source:
`b4_turgor_change_by_bed_day.csv`.

| Date | W1 (3 clips) | W2 (9) | W3 (9) |
|---|---|---|---|
| 3–6 Sep | −1.3 to +0.1 | −1.0 to +0.3 | −0.4 to +1.3 |
| 7 Sep | −1.0 | (missing) | +6.5 |
| 8 Sep | +0.8 | +2.9 | +9.7 |
| 9–10 Sep | +1.9 | +5.2 to +5.3 | +10.8 to +12.3 |
| 11–14 Sep | +1.5 to +2.8 | +12.0 to +19.1 | +10.7 to +11.6 |

- Measured turgor did not change in any bed during 3–6 Sep.
- A turgor decline appears in W3 from about 7 Sep and in W2 from about 8–11 Sep.
- Stress-window classification on 4–6 Sep therefore cannot be attributed to a measured turgor
  loss.


## Post-review: shared acquisition references (2026-12-12; not part of the prospective plan)

Plan: [../preregistration/e6_reference_aware_sensitivity.md](../preregistration/e6_reference_aware_sensitivity.md),
frozen internally (hash in the private log) after the exact audit below and before any model in
it was fitted. Code: `scripts/13_sugarbeet.py --stage refaudit` and `--stage refaware`.

### Exact dependency audit

Stable SHA-256 identifiers were computed from each cube's stored reference spectrum (DN values
and multiplier). Outputs: `acquisition_ids.csv`, `fold_assignments_original.csv`,
`refaudit_*.csv`.

- **Folds reproduced exactly:** same code, seed and environment. Every original protocol
  reproduces the saved predictions with maximum absolute probability difference 0.
- **374 distinct reference IDs**, in exact 1:1 correspondence with the 374 bed × row × run groups.
  - No reference spans two rows, beds, dates or runs.
  - Identical references and shared bed-row-date metadata therefore coincide in this subset; the
    two counts below are equal because the run is fixed per date.
  - Each plant cube nevertheless has its own scan-line timestamp, so plants share the reference,
    not the image.
- 102 references are shared by ≥ 2 drawn plants (225 of 497 cubes).
- 114 cubes have reference bands at the 255 DN ceiling (saturated). This is reported, not acted
  on.

**Exact train/test overlap under the original protocols:**

| Protocol | Test rows sharing their exact reference with training |
|---|---|
| Plant-grouped (B1 spectra, gray reference), pre-treatment | 79 of 209 (37.8 %) |
| Plant-grouped background, pre-treatment | 68 of 197 |
| Plant-grouped, stress window (spectra, reference) | 99 of 264 (37.5 %) |
| Plant-grouped background, stress window | 83 of 198 |
| Random rows (N0) | 106 of 264 |
| Deficit-bed held out (C) | 33 of 264 (via the W1 halves) |
| Leave-one-day-out, unseen plant + day, forward | 0 (references never span dates) |

**Which features inherit the dependency?**
- The gray-reference feature is the shared resource itself.
- Corrected plant spectra inherit it through the division by the reference.
- Uncorrected values (U1, U2) and background spectra do not use the reference arithmetically.
  They are, however, captured in the same row scan under the same illumination, so they can
  share acquisition conditions.
- Grouping by bed row removes all of these at once.

### Reference-aware results (fixed model; balanced accuracy; row-cluster 95 % CI)

Bed-row grouping (RG) uses 18 groups (6 rows per bed, 6 control rows). The connected components
of the plant/reference dependency graph are exactly these 18 bed rows, so CC = RG. All folds
have both classes in training, and coverage is 100 %.

| Pre-treatment (209 rows) | Plant-grouped (original) | **Bed-row grouped** | Unseen plant + day | Unseen row + day |
|---|---|---|---|---|
| **S plant spectra** | 0.749 (0.677–0.798) | **0.672 (0.605–0.722)** | 0.615 (0.551–0.667) | 0.628 (0.561–0.679) |
| R gray reference only | 0.846 (0.771–0.898) | **0.808 (0.750–0.852)** | 0.612 (0.571–0.651) | 0.619 (0.567–0.667) |
| G background only (197) | 0.639 (0.544–0.716) | 0.627 (0.547–0.718) | 0.502 (0.428–0.576) | 0.564 (0.485–0.634) |
| Z canopy size only | 0.540 (0.493–0.589) | 0.534 (0.474–0.592) | 0.544 (0.500–0.590) | 0.537 (0.489–0.586) |
| U1 uncorrected, corrected-image mask | 0.772 (0.733–0.823) | 0.758 (0.715–0.805) | 0.576 (0.527–0.622) | 0.582 (0.541–0.633) |
| U2 uncorrected, reference-independent mask | 0.755 (0.688–0.816) | 0.761 (0.697–0.829) | 0.607 (0.556–0.660) | 0.585 (0.542–0.637) |

| Stress window (264 rows) | Plant-grouped | Bed-row grouped | Unseen plant + day | Unseen row + day |
|---|---|---|---|---|
| S plant spectra | 0.855 (0.724–0.926) | 0.827 (0.682–0.912) | 0.781 (0.668–0.851) | 0.770 (0.627–0.853) |
| R gray reference only | 0.949 (0.912–0.974) | 0.943 (0.908–0.968) | 0.903 (0.861–0.934) | 0.866 (0.795–0.912) |
| B plant-referenced | 0.824 (0.620–0.943) | 0.790 (0.591–0.912) | 0.795 (0.594–0.912) | 0.793 (0.590–0.911) |
| Z canopy size only | 0.861 (0.777–0.912) | 0.858 (0.771–0.912) | 0.864 (0.795–0.907) | 0.858 (0.785–0.904) |

Plant-cluster intervals, ROC-AUC, fold and group counts, class counts and the predicted-deficit
share are in `refaware_results.csv`. Per-observation predictions with fold IDs are in
`refaware_predictions.csv`, and the U2 mask QA is in `refaware_u2_mask_qa.csv` (median Jaccard
with the corrected mask 0.73–0.90; no cube excluded).

**Paired contrasts, plant-grouped − bed-row grouped (identical rows, row-cluster CI):**
- Pre-treatment spectra: **+0.077 (0.024–0.116), reduction demonstrated.**
- Pre-treatment gray reference: +0.038 (0.001–0.065), reduction demonstrated, though small.
- Pre-treatment background, canopy size, U1, U2: no detectable change.
- Stress window: spectra +0.028 (−0.003 to 0.077), no detectable change; plant-referenced +0.034
  (0.003–0.077), a small reduction.

### Interpretation (rules frozen in the post-review plan)

- **The pre-treatment separation survives reference-aware evaluation:** row-cluster lower bound
  0.605 > 0.5. Part of the original 0.749 depended on shared acquisition resources; about 0.08
  of balanced accuracy was lost when test rows could no longer share a reference or a row with
  training.
- **The gray reference still predicts the future group for unseen rows (0.808).** A test
  reference is never seen in training under this boundary, so bed-level differences between
  reference spectra generalise across rows. This strengthens the diagnostic warning about the
  calibration channel. It does not identify its cause.
- **Removing the reference entirely (U2) does not remove the separation (0.761).** Uncorrected
  values separate the groups at least as well as corrected spectra under bed-row grouping. This
  is consistent with bed-level acquisition or illumination differences, with pre-existing plant
  differences, or both. The design cannot separate them.
- **Unseen day costs more than unseen row** before treatment (spectra 0.615–0.628, reference
  0.612–0.619). This is descriptive.
- Bed and treatment remain completely confounded: three beds, one control bed. No analysis here
  separates their causal effects. The row-cluster intervals capture acquisition-level dependence
  within beds, not bed-level or treatment-assignment uncertainty, which cannot be estimated from
  three beds.

**Revised E6 conclusion.** The naive reading (0.87 = deficit detection) still fails: the future
treatment group was predictable before treatment under every boundary tested, including the
strongest one (unseen row + unseen day, 0.628, lower bound 0.561). The size of that pre-treatment
separation was overstated by plant-only grouping (0.749 vs 0.672).
