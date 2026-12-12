# Analysis plan — physiological targets in the potato dataset (extension E1)

**Status: frozen before execution, but NOT a confirmatory pre-registration.**
Written on 2026-12-08, after the potato spectra had already been analysed in this
repository (P0–P4f, `outputs/tables/potato/`) and after the column names and first three
rows of `measurements.xlsx` had been inspected. No physiological column had been
summarised, plotted, tested or modelled before this file was committed. Because the same
70 plants and the same spectra underlie the earlier treatment-label results, everything
below is **exploratory with respect to the dataset** and frozen only with respect to the
new physiological analyses. Deviations are listed at the bottom.

## Why

The potato unseen-session collapse (water deficit, VNIR: P1 plant-grouped 0.843 →
P2 leave-one-session-out 0.476) has at least three non-exclusive explanations:

1. **Acquisition shift** — the spectral signature of the same physiological state moves
   between sessions (illumination, calibration, handling).
2. **Label validity** — the categorical treatment label does not mean the same
   physiological state in every session (watering was withheld only 3–5 days before each
   imaging; plants also age from DAI 10 to DAI 70).
3. **Threshold / calibration shift** — the classifier still ranks plants correctly within
   a new session, but its decision threshold is wrong there.

The record publishes per-plant, per-session gas-exchange and fluorescence measurements
(`gsw_DAI_*` stomatal conductance, `Photo_DAI_*` net photosynthesis, `PhiPS2_DAI_*`
PSII operating efficiency, `Height_DAI*`), measured on the same plants and in the same
sessions as the spectra. These columns make the three explanations partly separable.
They have not been used by this repository before.

## Units and data

One row = one plant × session (70 × 3 = 210), identical to the existing potato table.
Plant is the unit of replication; all uncertainty is plant-cluster bootstrap (2,000
resamples) or plant-level permutation. End-of-experiment single measurements
(`leaf_area`, `Plant_fwt`, `Pf_cyst`, `Rf`) are not used as session targets.
`gsw` is analysed as log(gsw) (strictly positive, right-skewed conductance); this choice
is fixed here, not selected by results.

## Pre-specified analyses

**H1 — label validity (descriptive + tests).** Per session, WD − WW difference in
log gsw, Photo and PhiPS2: Hedges' g and a permutation p-value with water labels
permuted among plants *within nematode cell* (9,999 permutations). Holm correction over
the 9 tests (3 traits × 3 sessions). Height reported descriptively only.

**H2 — physiology-only classification of the water label.** Features: same-session
[log gsw, Photo, PhiPS2]. Fixed model (standardise → L2 logistic regression, C = 1; no
selection, 3 features). Protocols: P0w (within-session 7-fold), P1 (plant-grouped
7-fold, same folds as the spectral analysis), P2 (leave-one-session-out).
Question: does a *physiological* description of the plants also lose the water label
across sessions? If yes, explanation 2 (label/physiology relation changes) is supported
and the spectral collapse cannot be attributed to acquisition shift alone.

**H3 — spectral regression of physiology.** VNIR SNV signatures → log gsw (primary),
Photo and PhiPS2 (secondary). Model: standardise → PLS regression, n_components ∈
{2, 3, 5, 8, 10}, selected by inner CV of the same grouping type as the outer protocol
(the existing `inner_splits`). Protocols: P0 random 5-fold, P1 plant-grouped 7-fold,
P2 leave-one-session-out, P4 unseen plant + unseen session.
Metrics: pooled R² and RMSE, and **mean within-session Spearman ρ** (primary for P2,
because session-level shifts in mean gsw make pooled R² uninformative about whether
plants are ranked correctly within a new session). Plant-cluster bootstrap CIs.

**H4 — threshold-free diagnostic.** Under P2, within each held-out session, ROC AUC for
the water label of (a) the spectral water classifier's decision score (nested selection
over the existing 15-configuration grid, as in P2), and (b) the negated predicted log gsw
from H3 (lower predicted conductance → WD). Reported next to balanced accuracy. Paired
plant-cluster bootstrap of the AUC difference (b − a) per session and averaged.
Interpretation: AUC ≫ 0.5 with balanced accuracy ≈ 0.5 indicates threshold/calibration
shift (explanation 3) rather than loss of information.

**H5 — transductive session centering (labelled as transductive).** Each session's
mean SNV spectrum, computed from **all unlabeled rows of that session including the
held-out one**, is subtracted before P2 classification. This uses unlabeled target-session
data and is therefore **unsupervised domain adaptation, not inductive domain
generalisation**; it is reported as such and never as unseen-target performance. It
corresponds to a deployment where a whole batch of plants is imaged on the new day and
the batch contains both treatment groups in comparable proportions (balanced here by
design — an assumption that would not hold in general).

## Decision rules declared in advance

* H1: a trait "separates" the water groups in a session if the Holm-adjusted p < 0.05.
* H2/H3/H4/H5: interpreted from point estimates with 95 % plant-cluster CIs; no claim of
  superiority is made unless a paired CI excludes 0. No additional targets, models,
  transforms or protocols will be added after seeing results except as listed deviations.

## Deviations

**D1 (recorded before any result was computed).** Running the loader showed that 2 of
210 `gsw` values are negative (plants 53 and 68 at DAI 70, −0.013 and −0.007 mol m⁻² s⁻¹;
negative conductance is physically impossible and reflects instrument noise around zero),
so log(gsw) is undefined for them. They are clipped to 0.005 mol m⁻² s⁻¹ — below the
smallest positive value observed (0.0075) — before the log transform. The primary H3
metric (within-session Spearman ρ) is rank-based, and both values are the lowest in their
session with or without clipping, so the choice of floor does not affect it.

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

**Not affected:** the H1 within-session permutation tests. The post-hoc modality × protocol
interaction (reported in E1) is not part of this plan and is labelled post-hoc.
