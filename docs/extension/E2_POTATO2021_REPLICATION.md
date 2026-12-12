# Extension E2: independent-experiment replication on the Potato-CV dataset (two cultivars, five sessions)

Dataset names follow [NAMING_AND_PROVENANCE.md](NAMING_AND_PROVENANCE.md). Code identifiers
(`potato2021`) are historical and refer to Potato-CV.

- **Plan:** [`../preregistration/potato2021_replication.md`](../preregistration/potato2021_replication.md). It was frozen before download and has hashes in the private freeze log. Appended to it: D0 (data encoding), A1 (deployment tiers), and **D1 (partial-tile read, added before any spectrum was aggregated)**.
- **Code:** `src/plant_stress/data/potato2021.py`, `src/plant_stress/evaluation/potato2021.py`, `src/plant_stress/evaluation/deployment_tiers.py`.
- **Tests:** `tests/test_potato2021.py`.
- **Tables:** `outputs/tables/potato2021/`, `outputs/tables/deployment_tiers/`.
- **Figure:** `outputs/figures/extension/figE2_potato2021_replication.png`.
- **Data audit:** [`../../data/external/potato2021/README.md`](../../data/external/potato2021/README.md).

```bash
PYTHONPATH=src python scripts/08_potato2021.py --stage manifest   # ~5 MB of ZIP directories
PYTHONPATH=src python scripts/08_potato2021.py --stage fetch      # 969 tile prefixes; ~35 min with Zenodo throttling
PYTHONPATH=src python scripts/08_potato2021.py --stage run        # ~1 h, CPU
PYTHONPATH=src python scripts/08_potato2021.py --stage variance
PYTHONPATH=src python scripts/08_potato2021.py --stage tiers
PYTHONPATH=src python scripts/08_potato2021.py --stage figure
```

## What kind of replication this is

Potato-CV (Lapajne et al., *Plants* 2024; Zenodo 10.5281/zenodo.7936850; images acquired
2022-05-11 to 2022-06-08) and Potato-NW (Lapajne et al. 2025; Zenodo 14267877; experiment run in
2021) come from **the same laboratory**: same platform, cameras and processing group. The Zenodo
description of Potato-CV says 2021; the tile timestamps and the article say 2022 (see "Experiment
year" below).
E2 is therefore an **independent-experiment** replication:
- different plants, year, cultivars, drought regime (tensiometer-controlled sustained deficit) and
  number of sessions (5);
- it is **not** an independent-laboratory replication. That role is filled by E3 (lettuce) and E4
  (maize).

## Data actually used

- **Labels.** 47 plants present in all five sessions: Krka control 15, Krka drought 14, Savinja
  control 9, Savinja drought 9. All 51 labels are used as a sensitivity set. K = control and
  S = drought, confirmed against the article's counts.
- **Tiles.** Four evenly spaced 64 × 64 tiles per plant-session, out of 9,718 (969 tiles selected).
- **Deviation D1.** Only the first 8 of 64 raster lines of each tile were read, because of Zenodo
  per-connection throttling. Of 17 tiles fetched in full before D1, the prefix and full-tile VNIR
  spectra correlate at r = 0.9996 (median; minimum 0.994). The raw reflectance level differs by
  11 % on average (3–26 %), which per-row SNV largely removes.
- **Features.** Pixel-weighted mean over plant pixels per plant-session, then SNV. VNIR uses 150
  bands (primary). VNIR+SWIR is a block-wise-SNV sensitivity variant.

## Results

VNIR, K = 4, primary 47 plants. Plant-cluster bootstrap 95 % CIs; each plant is resampled with
all of its sessions (corrected 2026-12-10; previously plants were resampled independently within
each session, see [REVIEW_CORRECTIONS_2026-12-10.md](REVIEW_CORRECTIONS_2026-12-10.md)). Chance =
0.5; 49 % of rows are drought.

| Protocol | Balanced accuracy | Within-session AUC | Share predicted drought |
|---|---|---|---|
| Q0 random | 0.612 (0.538–0.689) | 0.616 | 0.49 |
| Q0w within session | 0.596 (0.515–0.671) | 0.618 | 0.53 |
| Q1 plant-grouped | 0.579 (0.493–0.663) | 0.628 | 0.51 |
| Q1c plant-grouped within cultivar | 0.588 (0.506–0.669) | 0.571 | 0.54 |
| Q2 leave-one-session-out | 0.569 (0.490–0.640) | 0.631 | 0.45 |
| Q2c LOSO within cultivar | 0.578 (0.504–0.650) | 0.602 | 0.47 |
| Q3 forward (sessions 1..k → k+1) | 0.556 (0.507–0.602) | 0.573 | 0.39 |
| Q4 unseen plant + session | 0.584 (0.494–0.664) | 0.628 | 0.54 |
| C1 leave-one-cultivar-out | 0.599 (0.483–0.709) | 0.637 | 0.66 |

Pre-specified contrasts (identical rows; plant-cluster bootstrap):

| Contrast | Potato-CV Δ | 95 % CI | Potato-NW reference | Verdict |
|---|---|---|---|---|
| **R1** Q1 − Q2 (session boundary) | **0.010** | −0.045 to 0.061 | 0.367 | **not replicated** |
| R2 Q0 − Q1 (plant leakage) | 0.034 | −0.041 to 0.110 | 0.029 | consistent (both small) |
| R3 Q2 − Q4 (adding the plant boundary to the session boundary) | −0.015 | −0.059 to 0.029 | — | no effect |
| Q0w − Q2 | 0.027 | −0.040 to 0.096 | — | no effect |

R1 is not replicated in any sensitivity variant:

| Variant | R1 Q1 − Q2 | 95 % CI |
|---|---|---|
| K = 2 tiles | −0.011 | −0.077 to 0.058 |
| all 51 plants | −0.004 | −0.066 to 0.059 |
| VNIR+SWIR | −0.043 | −0.105 to 0.022 |

**Per session (R4).** Accuracy rises with drought duration, identically under plant-grouped and
session-held-out evaluation:

| Session | Q1 | Q2 | Q2 AUC |
|---|---|---|---|
| 1 | 0.44 | 0.40 | 0.50 |
| 2 | 0.49 | 0.54 | 0.61 |
| 3 | 0.64 | 0.62 | 0.70 |
| 4 | 0.66 | 0.59 | 0.59 |
| 5 | 0.66 | 0.70 | 0.76 |

Session 1 is at chance under every protocol. Forward prediction into session 5 (training on
sessions 1–4) gives 0.70.

**Per cultivar.**
- Krka → Savinja: 0.667. Savinja → Krka: 0.565, with **88 % of Krka rows predicted drought**.
- In this direction the ranking is partly retained (within-session AUC 0.68), with a large
  predicted-positive-rate discrepancy (88 % predicted drought vs 50 % true). Maize TF → DR shows a
  similar combination. It is not a general pattern (see [CALIBRATION_RANKING.md](CALIBRATION_RANKING.md)).

**Variance partition (R5, descriptive), share of spectral sum of squares:**

| Component | Share |
|---|---|
| session | 37.9 % |
| plant within group | 17.9 % |
| cultivar × treatment group | 7.0 % (water treatment alone: 1.1 %) |
| session × group | 3.6 % |
| residual | 33.6 % |

Acquisition session dominates the spectra, as in the Potato-NW data.

**Deployment tiers (Amendment A1, pre-specified for Potato-CV).** Mean over held-out sessions, K = 4:

| Arm | Balanced accuracy | Δ vs unseen session (95 % range over draws) |
|---|---|---|
| k = 0 unseen session (fixed model) | 0.539 | — |
| R6 sparse testing, 3 labelled plants per class | 0.557 | +0.017 (−0.005 to 0.049) |
| R7 control-referenced normalisation | 0.559 | +0.019 (−0.016 to 0.042) |

Neither tier helps materially, matching the exploratory Potato-NW result (R6 +0.065, R7 +0.049).

Selected models varied across folds: RBF-SVM 23, PCA-LDA 21, linear SVM 17, PLS-DA 17, logistic 13.

## Interpretation

1. **The Potato-NW session gap does not replicate.** This is the primary pre-registered result
   and is reported as a failed replication. A Potato-NW-sized gap (0.37) was not reproduced and
   is excluded by the interval; small gaps remain compatible with the data (see "Re-examination
   of the floor-effect explanation" below). The failure is therefore evidence against a large
   session gap in this experiment, not evidence that there is no session gap.
   - In Potato-CV even random and plant-grouped splits reach only about 0.58–0.61, so in-domain
     signal is weak and the sensitivity of the test to small or moderate gaps is low. No formal
     power analysis was done.
   - The dataset authors report similarly modest plant-independent performance on these data with
     deep models on whole tiles: AUC 0.74 (Krka) and 0.64 (Savinja), F1 about 0.65. Our numbers are
     therefore unlikely to be mainly an artefact of deviation D1, though D1 and the 4-tile sampling
     cannot have *helped*. The D1 check (40 full tiles, below) supports this but does not
     establish equivalence with a full-tile evaluation.
   - The correct statement: **in the Potato-CV experiment, drought is weakly recognisable from canopy
     spectra under any boundary, and the session boundary adds no detectable further loss.**
2. **Biological validity: the label becomes a spectral state only as the drought develops.**
   Session 1 is at chance and session 5 at 0.70, under both Q1 and Q2. This mirrors the authors'
   Krka trend (AUC 0.58 at imaging 1). According to the article's leaf-water-potential tables,
   physiology differs in every session (p ≤ 0.029, aggregate only; the labels cannot be joined per
   plant). So the treatment label is physiologically real from the start, but its spectral
   expression lags.
3. **Session dominance of the spectra replicates.** Session explains 38 % of spectral variance
   against about 1 % for water. Large session variance does *not* automatically produce a large
   LOSO accuracy loss: in Potato-CV the drought signal is small but apparently similar in form across
   sessions, so withholding a session costs little.
4. **Leave-one-cultivar-out gives a one-sided prediction** (88 % drought) with AUC 0.68: the
   ranking partly transfers while the threshold does not. This is not a general rule. In
   Potato-NW the DAI 10 *ranking* reverses (AUC 0.24–0.33), so "ranking transfers, threshold
   does not" fails there. Phase 5 of the consolidation analyses this per dataset
   (`docs/extension/CALIBRATION_RANKING.md`).

## Contradictory results, stated plainly

| Dataset | Plant-grouped | Held-out session or period | Gap |
|---|---|---|---|
| Potato-NW | 0.84 | 0.48 | 0.37 (to chance) |
| Potato-CV, same laboratory | 0.58 | 0.57 | 0.01 |
| Maize E4, independent laboratory | 0.86 | 0.78 | 0.08 |
| Lettuce E3, independent laboratory | — | — | about 0.07 growout cost, the same for spectra and omics |

The large Potato-NW gap is therefore **specific to that experiment**. Its likely contributors:
- the acute deficit (watering stopped 3–5 days before each session, verified in the article),
  with a weak and undetected water effect at DAI 40 in nematode-inoculated plants (E1 audit,
  g −0.18, CI −0.71 to +0.33);
- three discrete sessions at different developmental stages.

The evidence does not support calling it a general property of longitudinal HSI drought
classification. Three other experiments show smaller gaps, but they differ in species, water
regime and acquisition, so this is not a controlled comparison.


## Consolidation audit (post-hoc, 2026-12-09)

Code: `src/plant_stress/evaluation/consolidation.py`. Tables: `outputs/tables/consolidation/`.

### Experiment year

The tile file names carry acquisition timestamps from 2022-05-11 to 2022-06-08 (five weekly
sessions). This agrees with the article (April–August 2022) and contradicts the Zenodo
description (2021). Potato-CV and Potato-NW (2021) are therefore separate experiments one year
apart. See [NAMING_AND_PROVENANCE.md](NAMING_AND_PROVENANCE.md).

### Krka plant count (15 control labels observed, 14 reported)

The archive has KK-K-01 to KK-K-15 present in all five sessions, while the article reports 14
Krka plants per treatment. The original metadata cannot resolve which label is extra. As a
sensitivity analysis decided in advance, each of the 15 labels was dropped in turn and R1 was
recomputed with the frozen nested pipeline (`krka_loo.csv`). There was no performance-based
exclusion.

| | min | median | max |
|---|---|---|---|
| Q1 | 0.574 | 0.613 | 0.648 |
| Q2 | 0.552 | 0.600 | 0.617 |
| R1 = Q1 − Q2 | −0.013 | 0.009 | 0.043 |

No variant's 95 % CI excludes 0. The failed replication does not depend on the extra plant.

### Deviation D1 (first 8 of 64 raster lines)

D1 was checked against 40 complete, CRC-verified tiles: 2 per cultivar × treatment × session,
drawn with a fixed seed and without reference to any result (`prefix_full_*.csv`).

- **Spectral shape is preserved.** Median r = 0.9995 (min 0.982). Median SNV RMSE of the prefix
  vs the full tile is 0.033, against 0.021 for the other 8-line strips of the same tile. The
  prefix is no worse than an arbitrary strip by more than about 1.5×.
- **Level differs.** Median relative absolute deviation of raw reflectance is 9.6 % (per band
  7–25 %), with median signed bias −2.5 %. No stratum shows a systematic bias: cultivar −4.2 /
  +2.1 %, treatment −3.4 / +2.0 %, sessions −6.6 to +2.8 %. SNV removes level and scale, so
  this deviation does not enter the models.
- **Within-tile variability** in the prefix is 0.90× that of the full tile: an 8-line strip
  samples less of the canopy.
- **Treatment contrast.** The drought − control mean SNV difference correlates between prefix
  and full tiles at r = 0.92–0.96 in sessions 2–5 and 0.61 in session 1, where there is no
  detectable signal. Its norm is 1.3–2.2× larger in the prefix. With 4 tiles per cell this is
  consistent with added sampling noise, and there is no sign that signal was removed.
- **Classifier scores.** A fixed classifier trained on the E2 prefix features ranks the full
  tiles almost as it ranks the prefixes (Spearman 0.89, sign agreement 0.90).
- **Conclusion.** D1 adds sampling noise but does not remove or reorient the treatment signal.
  Combined with the authors' own modest whole-tile results (AUC 0.64–0.74), D1 is an unlikely
  explanation of the weak signal. Forty tiles (2 per cultivar × treatment × session) do not
  establish that prefix-based and full-tile evaluations are equivalent; a small or moderate
  attenuation cannot be excluded, and no full-tile re-run of the classifiers was done.

### Re-examination of the floor-effect explanation

Per-session accuracy (primary variant):

| Session | Q0w within-session bacc / AUC | Q1 bacc | Q2 bacc |
|---|---|---|---|
| 1 | 0.511 / 0.495 | 0.444 | 0.399 |
| 2 | 0.574 / 0.596 | 0.492 | 0.535 |
| 3 | 0.618 / 0.634 | 0.640 | 0.622 |
| 4 | 0.618 / 0.625 | 0.659 | 0.593 |
| 5 | 0.661 / 0.739 | 0.659 | 0.697 |

The earlier label "floor effect" conflated several explanations. Separately:

- **Weak signal, and development-dependent.** Even within a session, with no boundary at all,
  drought is not detectable in session 1 (AUC 0.50) and only moderately detectable by session 5
  (0.74). This is the main constraint.
- **What the interval supports (corrected 2026-12-10).** The R1 CI (−0.045 to 0.061) excludes
  a Potato-NW-sized gap (0.37) and any gap above about 0.06. Small gaps, including a moderate one
  of about 0.05, remain compatible with the data. No power analysis was done, so 0.06 is **not** a
  minimum detectable effect. The earlier statement that a gap "can be at most Q1 − 0.5" was wrong
  and is withdrawn: balanced accuracy can fall below chance (Potato-NW P2 at DAI 10 reached 0.46, with a reversed
  ranking), so in-domain accuracy minus chance is not the maximum possible loss.
- **No consistent gap where signal exists.** In sessions 3–5, where within-session signal is
  present, Q2 is below Q1 in one session (4), above in one (5) and equal in one (3).
- **Extraction limits (D1, 4 tiles per plant-session).** Not a likely main cause (above).
- **Separate cause, cultivar shift.** The pooled model mixes two cultivars; C1 shows a strong
  threshold shift between them.

**Reformulated conclusion.** A Potato-NW-sized session gap was not reproduced in Potato-CV; the
interval excludes it. Small gaps remain compatible with the data. Because drought is only weakly
detectable even within sessions, the experiment cannot show whether a gap appears when the
within-session signal is strong.
