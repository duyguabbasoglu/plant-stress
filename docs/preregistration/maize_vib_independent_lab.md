# Analysis plan: independent-laboratory test of plant-grouped vs time-held-out evaluation in maize (extension E4)

**Status: frozen before any spectrum of this dataset was modelled or summarised by treatment.**
Written 2026-12-09.

Computed before freezing:
- the file structure;
- row counts per treatment, genotype, calendar date and day after V5;
- images per pot-date;
- the distribution of plant-pixel counts.

Read before freezing: the article's methods (Europe PMC PMC10668392). No reflectance value has
been aggregated by treatment, and no classifier has been fitted. Deviations will be appended at
the bottom.

## Dataset

Mertens, S. et al. (2023). *Monitoring of drought stress and transpiration rate using proximal
thermal and hyperspectral imaging in an indoor automated plant phenotyping platform.*
Plant Methods 19:132. doi:10.1186/s13007-023-01102-1 (CC BY 4.0).

Data: Zenodo 10.5281/zenodo.7807989 (CC BY 4.0), `processed_data.7z`, 12.9 MB, MD5
`de69218bb8e260bf50dbf3ec3f82076b`.

The data come from VIB-UGent PHENOVISION (Belgium): a **different laboratory, country, crop,
platform and camera** from every other dataset in this repository.

### TF experiment (primary)

- 288 imaged pots, one plant per pot. Eight maize inbreds × {Control, V5_severe}, 18 pots per
  cell.
- All plants were watered to 2.4 g g⁻¹ until the V5 stage. Then water was withheld from drought
  plants until 1.4 g g⁻¹ (about −100 kPa), reached within at most 10 days (the acute phase), and
  held there afterwards (steady state).
- The column `day` is **days after V5, i.e. after drought onset, per plant**. Genotypes differ in
  developmental timing, so calendar date and day after V5 are not aligned.
- Spectra: the per-plant mean reflectance of the "intermediate light" illumination class after
  distance correction. VNIR has 194 bands, 394–1006 nm.
- In the processed file: 1,105 pot-dates (1,460 images) between 2019-03-27 and 2019-06-13;
  1–12 dates per pot.

### DR experiment (secondary)

- Genotype B104 only: WW 2.4 g g⁻¹, and WD 1.6 / 1.4 / 1.0 / 0.8 g g⁻¹.
- 26 imaged pots, randomly positioned, 7 dates (January–March 2019).

## Questions

- **M1 (evaluation validity, primary).** In an independent laboratory, does holding out the
  acquisition time reduce estimated drought-recognition accuracy relative to a pot-grouped split?
  - Contrast: Δ_T = bacc(M-P) − bacc(M-WP) on identical rows.
  - Secondary contrast: bacc(M-P) − bacc(M-W).
- **M2 (genotype generalisation).** Does a spectral drought model transfer to an unseen genotype?
  Δ_G = bacc(M-P) − bacc(M-G).
- **M3 (negative control).** At day 0 (drought onset, both groups still at 2.4 g g⁻¹),
  pot-grouped accuracy should be at chance.
- **M4 (independent experiment, same laboratory; descriptive).** A model trained on TF transfers
  to the DR experiment.
- **M5 (leakage reference).** Random row-level split minus pot-grouped split.

## Units and preprocessing

- Rows: one per pot × calendar date. Multiple images of a pot on one date are averaged, weighted
  by plant-pixel count.
- Group unit: pot. Time block: ISO calendar week. Weeks 22–24 (44 pot-dates) are merged into one
  block, giving 10 blocks (weeks 13–21 and 22–24).
- Features: 194 VNIR bands, per-row SNV.
- `day`, `genotype`, `week` and `pixelNumber` are never features.
- Primary analysis set: TF rows with day ≥ 5 (942 rows, 288 pots; 451 Control / 491 drought).
- Sensitivity set: day ≥ 10 (858 rows), which keeps only the period at the target water content.
- Negative control set: day = 0 (111 rows, 101 pots).

## Protocols

The model selection grid is the repository grid (15 configurations). Selection is nested and uses
training rows only.

| ID | Train / test | Inner selection |
|---|---|---|
| M-R | random row-level stratified 5-fold (stratum = genotype × treatment) | random 3-fold |
| M-P | pot-grouped 5-fold (StratifiedGroupKFold, groups = pot, stratified by treatment) | pot-grouped 3-fold |
| M-W | leave-one-week-block-out; the test pots' rows from other weeks stay in training | week-grouped |
| M-WP | leave-one-week-block-out **and** all rows of test pots removed from training (unseen pot + unseen time) | pot × week grouped |
| M-G | leave-one-genotype-out (8 folds) | genotype-grouped |
| M-0 | day-0 rows, pot-grouped 5-fold | pot-grouped 3-fold |
| M-X | train on all TF day ≥ 5 rows; test on all DR pot-dates (WW = control; any WD level = drought) | pot-grouped 3-fold |

M-W and M-WP: a block whose test set lacks one class still contributes its rows to the pooled
metric. M-P, M-W, M-WP, M-G and M-R each predict every row of the primary set exactly once, so all
contrasts are on identical rows.

## Statistics and decision rules

Metrics:
- balanced accuracy and macro-F1;
- per-week-block and per-genotype accuracy;
- share predicted drought;
- confusion matrices.

CIs come from a pot-cluster bootstrap with 2,000 resamples, stratified by genotype. Paired
contrasts use the same resampling.

Decision rules:
- **M1:** the time boundary matters if the CI of Δ_T excludes 0. The 2024 potato value
  (session-held-out, 0.367) is a descriptive reference, not a test. The two designs differ:
  continuous imaging with staggered plants here, versus three discrete sessions there.
- **M2:** the genotype boundary matters if the CI of Δ_G excludes 0.
- **M3:** a confound is flagged if the day-0 CI lies entirely above 0.5.
- **M4:** descriptive only, because the DR experiment has 26 pots and one genotype.

Holm correction is applied across M1 and M2.

## Limitations known in advance

- The processed file holds a subset of the article's 14,744 images (1,460).
- Light-class extraction and distance correction were done by the authors.
- Calendar weeks are not discrete sessions: each week mixes plants at different days after V5.
- The DR and TF experiments differ in genotype set, drought levels and season.

## Deviations

(none at time of writing)

### Notes added after execution (2026-12-09)

* **Clarification, not a change.** The primary set (day ≥ 5) contains no week-13 rows, so M-W and
  M-WP have 9 week blocks (14–21 and 22–24), not 10. This follows mechanically from the frozen
  definitions.
* **Post-hoc analysis.** This was not in the plan. M-0 came out *below* chance, so a
  label-permutation null for the M-0 pipeline was computed afterwards (100 permutations of
  treatment between pots within genotype). It is reported as post-hoc.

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

**Not affected by clustering:** pots are nested in genotypes, so the genotype-stratified bootstrap
was already correct.

**p-values for M1/M2.** These were computed as two-sided bootstrap tail proportions, which gave
p = 0. They are replaced by a paired pot-level randomisation test (5,000 permutations; p never 0),
then Holm-corrected as planned. CIs remain the primary evidence.
