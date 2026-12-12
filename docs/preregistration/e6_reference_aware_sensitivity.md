# E6 post-review sensitivity plan: shared acquisition references (frozen 2026-12-12)

**Status.** Post-review sensitivity analysis. It is **not** part of the original prospective E6
plan (`prospective_checklist_test.md`, Amendments B-1 and B-2), and its results must never be
reported as prospective. The plan is frozen internally: its SHA-256 and UTC time are recorded
in the private freeze log before any model in this plan is fitted. That is an internal record,
not an independently timestamped public preregistration.

## Why

In ADA 2025, plants in one bed row share one gray-reference spectrum per imaging run. The
original plant-grouped protocol groups only by `plant_id`, so a test plant can share its exact
reference with training plants on the same day.

The exact audit (`sugarbeet_reference.reference_audit`, run before this plan) found:
- 374 distinct SHA-256 reference IDs, in exact 1:1 correspondence with the 374 bed × row × run
  groups;
- no reference spanning two rows, beds, dates or runs;
- 102 references shared by ≥ 2 drawn plants (225 of 497 cubes);
- under the original plant-grouped folds, 79 of 209 pre-treatment and 99 of 264 stress-window
  test observations share their exact reference with training observations of the same fold;
- the day-held-out protocols (leave-one-day-out, unseen plant + unseen day, forward) have zero
  overlap, because references never span dates.

The audit only established the dependency. No model in this plan had been fitted when it was
frozen.

## Data

- The same 24 plants, cubes, windows (pre 25 Aug – 2 Sep; stress 4–14 Sep), inclusion rule
  (≥ 200 plant pixels), labels (deficit = W2 or W3) and fixed L2 logistic regression as E6.
- No new download.
- Bed and treatment remain completely confounded: three beds, one control bed. No analysis here
  separates bed effects from treatment effects.

## Boundaries (all with the fixed model; nothing tuned)

1. **P, plant-grouped:** the original folds. StratifiedGroupKFold(5, shuffle, seed 20261210) on
   `plant_id`. This is the reference.
2. **RG, bed-row grouped (primary of this plan):** the same splitter on `bed_row` (18 groups:
   6 rows per bed, 6 control rows). It prevents both repeated-plant and shared-reference overlap,
   because every plant and every reference belongs to exactly one bed row.
3. **CC, dependency components:** the same splitter on the connected components of the graph
   whose nodes are cubes and whose edges join cubes of the same plant or the same reference ID.
   This is the finest grouping that prevents both kinds of overlap.
4. **PD, unseen plant + unseen day:** P folds × days. Training excludes the test plants and the
   test day; the test is the test plants on the test day.
5. **RD, unseen row + unseen day:** RG folds × days, built the same way.

Required for every boundary:
- assert zero exact-reference overlap and zero plant overlap between training and test (except
  P, which is the original);
- assert that every training fold contains both classes;
- report test coverage (the share of eligible observations that received exactly one prediction)
  and the numbers of folds and independent groups.

If any fold's training set lacks a class, the boundary is reported as **not testable** for that
feature set. It is not repaired.

## Feature sets (per window unless stated)

| Code | Features |
|---|---|
| S | Plant spectra: corrected reflectance, NDVI > 0.4 mask, median, 400–1000 nm, SNV (as E6) |
| R | Gray reference spectrum only (as E6 B6-ref) |
| G | Background spectrum only, cubes with ≥ 200 background px (as E6 B6-bg, Amendment B-2) |
| Z | Canopy size only (number of plant pixels, corrected mask) |
| U1 | Uncorrected plant values: (DN/255 − dark) without division by the reference, but with the **corrected-image** NDVI mask (the earlier post-hoc definition; it is not reference-independent) |
| U2 | Uncorrected plant values with a **reference-independent mask** (exploratory; definition below) |
| B | Plant-referenced: stress-window S minus the plant's own mean pre-treatment S (stress window only) |

**U2 mask definition (frozen here; not tuned on any classification result).**
1. In the central 128 × 128 window, compute U = DN/255 − D, where D is the single global dark
   reference, the same for every bed.
2. Compute r = (mean U over 790–810 nm − mean U over 660–680 nm) / (sum of the two), with a
   1e-6 floor on the denominator.
3. Set the threshold t by Otsu's method on that cube's r values (256 bins between its 1st and
   99th percentiles).
4. Plant pixels are r > t. A cube with fewer than 200 such pixels is excluded from U2 and the
   exclusion counted.
5. U2 spectrum = median U over the mask, 400–1000 nm, SNV.

Reported QA, used for no decision: the Jaccard overlap between the U2 and corrected masks, and
the U2 mask size by bed.

## Uncertainty

- Point estimates: balanced accuracy at 0.5 and ROC-AUC.
- Plant-cluster 95 % bootstrap (2,000 resamples, stratified by bed), as in E6.
- Row-cluster 95 % bootstrap (2,000 resamples of bed rows, stratified by bed; 6 rows per bed).
  This is the sensitivity interval for acquisition-level dependence.
- Neither interval reflects bed-level or treatment-assignment uncertainty. With three beds and
  one control bed, that uncertainty cannot be estimated, and no general treatment effect is
  inferred.
- Paired contrasts on identical rows: P − RG for S, R, G, Z and U1 in both windows. The 95 % CI
  comes from a paired row-cluster bootstrap. No p-values are computed for these contrasts.

## Interpretation rules (fixed now)

**Pre-treatment, spectra S under RG (primary question of this plan):**
- row-cluster lower bound > 0.5 → **pre-treatment separation survives reference-aware
  evaluation**;
- interval includes 0.5 → **not detectable under reference-aware evaluation**. This would mean
  the original B1 result depended at least partly on shared acquisition resources. It would not
  mean the groups are equal.

**Gray reference R, pre-treatment, under RG:** the same rules. Under RG a test reference is never
seen in training, so above-chance accuracy means bed-level reference differences generalise to
unseen rows.

**Any reduction P − RG:** "reduction demonstrated" only if the paired row-cluster CI excludes 0.
Otherwise "no detectable change".

**Every other cell is descriptive.** Multiplicity: 2 windows × up to 7 feature sets × 5
boundaries, so no cell other than the primary one is read as a confirmatory test.

## Outputs

`outputs/tables/sugarbeet/`:
- `refaware_predictions.csv`: every observation × analysis, with `split_id`;
- `refaware_folds.csv`;
- `refaware_results.csv`: both intervals, coverage, fold and group counts, class counts;
- `refaware_contrasts.csv`;
- `refaware_u2_mask_qa.csv`.

Existing E6 outputs are not modified.
