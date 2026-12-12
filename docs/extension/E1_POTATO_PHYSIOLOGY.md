# Extension E1 — physiological targets in the potato dataset

> **Update 2026-12-10 (E5).** A pre-specified test of the modality × protocol interaction in maize did **not** replicate it: +0.027 (−0.121 to +0.186), and Potato-NW's +0.333 lies above every maize upper bound. The Potato-NW interaction remains a single-experiment, post-hoc finding. See [E5_MAIZE_PHYSIOLOGY.md](E5_MAIZE_PHYSIOLOGY.md).

Plan (frozen before execution; exploratory with respect to the dataset, which had already
been analysed): [`../preregistration/potato_physiology.md`](../preregistration/potato_physiology.md).
Code: `src/plant_stress/evaluation/potato_physiology.py`. Tests: `tests/test_potato_physiology.py`.
Tables: `outputs/tables/potato_physiology/`. Figure: `outputs/figures/extension/figE1_potato_physiology.png`.

```bash
python scripts/06_run_external_validation.py --stage physiology          # ~4 min, CPU
python scripts/06_run_external_validation.py --stage physiology-figure
```

The original potato results (`outputs/tables/potato/`, `external_validation.csv`) are not
touched; `--stage all` still reproduces only them.

## Data used

`measurements.xlsx` in the potato record (Zenodo 10.5281/zenodo.14267877) gives, per pot and
per imaging session, stomatal conductance (`gsw_DAI_10/40/70`), net photosynthesis
(`Photo_DAI10`, `Photo_DAI_40`, `Photo_DAI_70` — note the inconsistent column naming),
PSII operating efficiency (`PhiPS2_DAI_*`) and plant height. They are measured on the same 70
plants in the same three sessions as the spectra, so they can be joined row-for-row at the level
of plant × session (verified in `test_physiology_is_same_session_and_row_aligned`). The
measurement protocol is not in the record, but it is given in the article (Lapajne et al. 2025,
*Plant Phenomics* 7:100127; full text via Europe PMC PMC13109338), verified 2026-12-09:
LI-6400XT on the youngest fully developed sun-exposed leaf, 1000 µmol m⁻² s⁻¹, 400 ppm CO₂,
09:30–13:00, at evaluations that "coincided with" the imaging sessions. The exact per-plant time
offset between imaging and gas exchange remains undocumented. The water deficit was an **acute
pulse**: watering was stopped 3–5 days before each assessment or imaging session, with moisture
otherwise held at 12–15 % of dry substrate weight. A "session" therefore also contains a
re-imposed deficit of 3–5 days whose exact length per session is not reported. See
[NAMING_AND_PROVENANCE.md](NAMING_AND_PROVENANCE.md).

Deviation D1: 2 of 210 `gsw` values are negative (instrument noise); clipped to
0.005 mol m⁻² s⁻¹ before log. Recorded before results were computed.

## Results (VNIR; plant-cluster bootstrap 95 % CIs)

### H1 — Is the water label physiologically valid in every session?

| Trait | DAI 10 g (Holm p) | DAI 40 g (Holm p) | DAI 70 g (Holm p) |
|---|---|---|---|
| log gsw | −1.30 (0.0009) | −0.45 (0.18) | −1.19 (0.0009) |
| Photo | −1.19 (0.0009) | −0.28 (0.48) | −0.98 (0.0009) |
| ΦPSII | −1.50 (0.0009) | −0.08 (0.74) | −0.84 (0.0016) |
| Height | −0.02 | +0.02 | −0.06 |

Water deficit has large physiological effects at DAI 10 and DAI 70. At DAI 40 the effects are
**much weaker and not statistically detectable after Holm correction** (log gsw g = −0.45, 95 %
CI −0.97 to +0.01; see A5). This does not show that the effect was absent at DAI 40. The
categorical label "WD" therefore does not denote an equally strong physiological state in every
session. Height shows no water effect at any
session, so the deficit is acute (watering withheld 3–5 days before imaging) rather than a
cumulative growth effect.

### H2 — Does a physiological description keep the label across sessions?

Fixed logistic regression on same-session [log gsw, Photo, ΦPSII]:

| Protocol | Balanced accuracy (95 % CI) |
|---|---|
| P0w within session | 0.676 (0.616–0.736) |
| P1 plant-grouped | 0.671 (0.607–0.733) |
| **P2 unseen session** | **0.638 (0.581–0.695)** |
| *for reference: VNIR spectra, P2 (existing result)* | *0.476 (0.408–0.545)* |

Physiology loses little when a whole session is withheld (0.671 → 0.638), whereas spectra
fall to chance (0.843 → 0.476). Per session, physiology reaches 0.757 (DAI 10) and 0.643
(DAI 70) under P2, and is near chance at DAI 40 under every protocol (0.51–0.53; CIs 0.40–0.64)
— consistent with the weak DAI 40 contrast in H1. **So the spectral collapse is not explained by
a weak label alone:** in the two sessions where the physiological contrast is large, a
physiological description transfers across sessions and the spectral description does not.

### H3 — Do spectra predict physiology across sessions?

PLS regression, nested component selection:

| Target | P1 R² | P1 within-session ρ | P2 R² | P2 within-session ρ |
|---|---|---|---|---|
| log gsw | 0.24 (0.11–0.36) | 0.34 (0.21–0.46) | −0.32 (−0.54 to −0.15) | 0.07 (−0.07 to 0.21) |
| Photo | 0.25 (0.13–0.36) | 0.19 (0.07–0.30) | −1.35 | 0.13 (−0.01 to 0.26) |
| ΦPSII | 0.39 (0.27–0.49) | 0.18 (0.05–0.29) | −1.94 | 0.08 (−0.06 to 0.21) |

Within the sessions seen in training, spectra carry modest physiological information. Under
leave-one-session-out the pooled R² is negative for every trait and the within-session rank
correlation is indistinguishable from zero. **Replacing the categorical label by a continuous
physiological target does not remove the session shift**: the spectrum–physiology mapping is
itself session-specific in these data.

### H4 — Threshold shift or loss/reversal of information?

Within-held-out-session ROC AUC for WD (P2):

| Score | DAI 10 | DAI 40 | DAI 70 |
|---|---|---|---|
| spectral classifier (nested, 15-config grid) | **0.24** | 0.50 | 0.61 |
| spectra → predicted log gsw (negated) | 0.30 | 0.55 | 0.64 |
| physiology classifier (for reference) | 0.77 | 0.59 | 0.79 |

At DAI 10 the spectral model trained on DAI 40 + 70 ranks plants **systematically in the wrong
direction** (AUC 0.24, CI 0.13–0.36): the collapse is not a calibration/threshold shift that a
re-thresholding would repair. Paired difference, predicted-gsw score minus classifier,
mean-within-session AUC: +0.047 (−0.033 to 0.125), no evidence of a difference.

### H5 — Transductive per-session centering (unsupervised adaptation, not domain generalisation)

Subtracting each session's unlabeled mean spectrum before P2: balanced accuracy 0.481 vs 0.476
inductive (paired Δ +0.005, −0.083 to 0.093). Simple batch centering does not help, which is
consistent with a change of *direction* rather than a shift of *offset*.

### Post-hoc (chosen after seeing H4; exploratory)

Cosine similarity between sessions of the WD − WW mean SNV spectrum: DAI10–40 −0.57
(−0.85 to 0.46), DAI10–70 0.03 (−0.36 to 0.53), DAI40–70 0.28 (−0.47 to 0.69). Point estimates
point to an unstable spectral direction, but the CIs are too wide to establish it.
(`posthoc_direction_stability.csv`)

## What this adds, and what it does not

* Adds: in a dataset with true plant IDs and same-session physiology, the unseen-session
  failure of spectral models (a) coexists with a physiologically valid label in two of three
  sessions, (b) is not shared by a physiological description of the same plants, (c) persists
  when the target is continuous physiology, (d) involves a ranking reversal in one session,
  and (e) is not fixed by batch centering.
* Does not establish: *why* the spectral expression changes (illumination, calibration,
  canopy size, leaf age and measurement time are all bundled in "session"); whether the
  pattern holds in other experiments; any causal statement. Three sessions remain a very small
  number of temporal domains, and session-level conclusions rest on n = 3.
* The DAI 40 finding means existing potato per-session accuracies at DAI 40 should be read as
  "label not physiologically expressed", not as a spectral failure.

## Audit of the E1 findings (post-hoc sensitivity analyses, 2026-12-09)

Added after all H1–H5 results were known; they test robustness and do not replace the frozen
estimates. Code: `run_audit()` in `potato_physiology.py`; tables
`outputs/tables/potato_physiology/audit_A*.csv`; run with
`python scripts/06_run_external_validation.py --stage physiology-audit`.

**Data definitions.** `gsw` (stomatal conductance), `Photo` (net CO₂ assimilation) and
`PhiPS2` (PSII operating efficiency, unitless) are the column names of a gas-exchange /
fluorescence system. *Update 2026-12-09:* the article was retrieved through Europe PMC and
names the LI-6400XT (LI-COR), so the LI-6400 units apply (gsw mol m⁻² s⁻¹, Photo
µmol m⁻² s⁻¹, ΦPSII unitless). The earlier statement that the instrument was unknown is
superseded. Missingness: 0 of
210 values missing for every trait. Row alignment with spectra: asserted per plant × session in
`test_physiology_is_same_session_and_row_aligned`. The article states that measurements coincided with the
imaging sessions; the per-plant offset is not documented.

**A1 — Paired physiology vs spectra on identical rows** (plant-cluster bootstrap; each plant is
resampled with all of its sessions — corrected 2026-12-10, see
[REVIEW_CORRECTIONS_2026-12-10.md](REVIEW_CORRECTIONS_2026-12-10.md)):

| Protocol | spectra | physiology | Δ phys − spec (95 % CI) |
|---|---|---|---|
| P0w within session | 0.924 | 0.676 | −0.248 (−0.314 to −0.181) |
| P1 plant-grouped | 0.843 | 0.671 | −0.171 (−0.257 to −0.083) |
| **P2 unseen session** | 0.476 | 0.638 | **+0.162 (+0.090 to +0.237)** |
| P2, DAI 10 | 0.457 | 0.757 | +0.300 (+0.203 to +0.389) |
| P2, DAI 40 | 0.486 | 0.514 | +0.029 (−0.130 to +0.189) |
| P2, DAI 70 | 0.486 | 0.643 | +0.157 (+0.077 to +0.242) |

The ordering reverses with the protocol: spectra are more informative *within* the sessions they
were trained on; physiology is more informative *across* sessions.

**Modality × protocol interaction (post-hoc, added 2026-12-10 at the independent review's
request).** The crossing was previously described from two separate contrasts. Estimated directly:

(Phys P2 − Spec P2) − (Phys P1 − Spec P1) = (0.638 − 0.476) − (0.671 − 0.843) = **+0.333**,
95 % CI **0.252 to 0.413** (5,000-resample plant-cluster bootstrap; each of the 70 plants is
resampled with all its rows in all four arms; 210 identical aligned rows).

- Code: `interaction_modality_by_protocol()` in `src/plant_stress/evaluation/potato_physiology.py`.
- Table: `outputs/tables/potato_physiology/posthoc_interaction_modality_by_protocol.csv`.
- The review's independent recomputation gave +0.3333 (0.254–0.411).
- **Status:** post-hoc (specified after A1 was seen). The interval is conditional on this
  experiment, its three sessions and the saved out-of-fold predictions. It describes these 70
  plants and three sessions; it is not an estimate for new sessions or experiments.

**A2/A3 — Trait and session dependence (P2).** No single trait drives the physiology result:
log gsw alone 0.648, Photo alone 0.671, ΦPSII alone 0.624; dropping any one trait gives
0.633–0.657. Removing DAI 40 from training and test: 0.643 (all three traits). Raw instead of
log gsw: 0.652.

**A4 — Clipping of the two negative gsw values.** H2 P2 balanced accuracy 0.638 (floor 0.005),
0.638 (0.001), 0.638 (0.0075), 0.652 (untransformed), 0.630 (two rows dropped); DAI 70 water
effect g between −1.09 and −1.24, p < 0.001 in every variant. Not material.

**A5 — DAI 40.** The pooled DAI 40 effect for log gsw is g = −0.45 with bootstrap CI −0.97 to
+0.01: compatible with a moderate effect, so it is **not evidence that water deficit had no
physiological effect** at DAI 40, only that it was much weaker than at DAI 10/70. Split by
nematode status (post-hoc subgroup, n = 7 + 7 controls, wide CIs, not multiplicity-corrected):

| DAI 40, log gsw | g (95 % CI) |
|---|---|
| nematode-free plants | −1.69 (−4.06 to −0.74) |
| nematode-inoculated plants | −0.18 (−0.71 to +0.33) |

The same pattern holds for Photo (−1.20 vs +0.01) and ΦPSII (−0.82 vs +0.20), and at DAI 10 the
water effect is large in both subgroups. A plausible, untested reading is a water × nematode
interaction around DAI 40 (inoculated WD plants had *higher* conductance than nematode-free WD
plants). Alternative explanations that cannot be excluded: differences in the timing of
watering withdrawal (stated as 3–5 days, not per session), measurement time of day, and chance
in a 7-plant subgroup. No causal claim is made.

**A6 — Single-session transfer matrix (fixed models, no selection).** The DAI 10 ranking
inversion comes from the DAI 40-trained model (spectral logistic regression trained on DAI 40,
tested on DAI 10: AUC 0.32; trained on DAI 70: 0.61; PLS-DA(5) 0.47 vs 0.66). DAI 40 is the
session where the spectral within-session accuracy is 0.90 while the physiological contrast is
weakest (physiology within-session 0.53). Physiology transfers with correct *ranking* in every
direction (AUC 0.56–0.78) but often with a wrong *threshold* (balanced accuracy 0.50–0.59 when
trained on DAI 10 or 40), consistent with session-wise changes in absolute gas-exchange levels.

**Assessment of the proposed interpretation.**

| Claim | Status |
|---|---|
| Treatment labels do not represent an equally strong physiological state at every session | **Supported** (DAI 40 effect much weaker, CI excludes the DAI 10/70 magnitude for ΦPSII and Photo); cannot say "absent" |
| Physiology retains predictive information across sessions | **Supported** in this experiment (0.638, CI 0.581–0.695; robust to trait, clipping and DAI 40 exclusion) |
| Spectra fail across sessions even where physiology retains information | **Supported** at DAI 10 and DAI 70 (paired Δ +0.30 and +0.16, CIs exclude 0) |
| Changing physiological effects partly contribute to, but do not fully explain, the spectral failure | **Consistent with the data, not established.** DAI 40 contributes (weak label, and the DAI 40-trained model inverts DAI 10), but spectra also fail at DAI 10/70 where the label is physiologically clear. "Session" still bundles acquisition, development and treatment timing; with 3 sessions no decomposition is identifiable |

Additional caution: the spectral model separates WD/WW at DAI 40 (0.90 within session) although
the measured physiology barely does. The spectra may be detecting a treatment correlate other
than leaf gas exchange (e.g. leaf water content, canopy structure, or an acquisition artefact
correlated with watering order); the data cannot distinguish these. This is a limitation of
*treatment prediction* as a proxy for *physiological-state prediction*: high within-session
treatment accuracy does not imply that the spectral signal tracks the measured stress state.


## Consolidation check: modality or dimensionality? (post-hoc, 2026-12-09)

Physiology has 3 features and spectra have 160. To test whether the cross-session physiology
advantage is just a capacity difference, spectra were reduced to 3 dimensions inside each
training fold, then the same fixed L2 logistic regression was applied
(`e1_dimension_matched()` in `src/plant_stress/evaluation/consolidation.py`;
`outputs/tables/consolidation/e1_dimension_matched.csv`).

| Features | P1 plant-grouped | P2 unseen session |
|---|---|---|
| physiology, 3 traits | 0.667 (0.601–0.729) | **0.648 (0.581–0.711)** |
| spectra, 160 bands | 0.786 (0.726–0.838) | 0.419 (0.361–0.473) |
| spectra, PCA-3 fitted in training fold | 0.505 (0.460–0.548) | 0.452 (0.413–0.488) |
| spectra, top-3 ANOVA bands in training fold | 0.638 (0.584–0.695) | 0.400 (0.337–0.461) |

- **Spectra limited to three dimensions still fail across sessions.** A pure feature-count
  explanation is therefore unlikely for the two reductions tried. (CIs corrected 2026-12-10:
  plants kept whole across sessions.)
- Matching the number of dimensions does **not** make the models equivalent in capacity or
  information content. PCA-3 spectra are weak even within sessions (P1 0.505), so the
  comparison shows that low-dimensional spectra do not transfer, not that physiology and spectra
  are otherwise matched.
- This does not identify a mechanism. The physiology traits are measured on one leaf with a
  controlled cuvette environment, so they are partly protected from acquisition conditions
  (illumination, canopy geometry) by design. "Physiology is more session-stable than these
  spectra" is supported. "Physiology is a better representation of drought" is not tested.
