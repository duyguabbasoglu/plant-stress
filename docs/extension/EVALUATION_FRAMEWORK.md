# A four-part validity checklist for plant-stress phenotyping models

**What this is.** A checklist distilled from applying the same analyses to five datasets from
four laboratories (Weeds, Potato-NW, Potato-CV, Lettuce, Maize). **What it is not:** a new
statistical method. Most individual checks are established practice in other fields:
- grouped and blocked cross-validation (Roberts et al. 2017, *Ecography*);
- external and temporal validation (TRIPOD; Steyerberg 2019);
- negative controls (Lipsitch et al. 2010, *Epidemiology*);
- shortcut and dataset-bias analysis (Geirhos et al. 2020; Torralba & Efros 2011);
- calibration assessment (Van Calster et al. 2019).

The project's contribution is the **combination**, applied systematically to stress
phenotyping. Several checks changed or qualified a conclusion in at least one of the five
datasets (column "Where it mattered"); others (A4, A5) are safeguards that were applied
throughout but whose effect was not measured here. The framework adds nothing beyond best
practice in prognostic-model and spatial-ecology research. It is under-applied in plant
phenotyping.

**Status of the evidence (revised 2026-12-10 after an independent review).** The five datasets
were used to *develop* the checklist. Their results illustrate it; they are **not** a
prospective validation of it. A prospective test on a dataset that played no part in its
development was frozen before any data were downloaded and has now been run on ADA 2025 sugar
beet ([E6_SUGARBEET_PROSPECTIVE.md](E6_SUGARBEET_PROSPECTIVE.md);
[plan](../preregistration/prospective_checklist_test.md)).
- The checklist changed the naive conclusion there: 0.87 accuracy, but the future treatment group
  was already predictable before irrigation stopped (0.75), and the calibration reference alone
  predicted it (0.85).
- Of the four pre-stated predictions, two were correct (P1, P3). The time-boundary prediction
  (P2) was inconclusive, and row-level inflation (P4) was not detected (which does not prove it
  was zero).
- A post-review audit (2026-12-12) found that plant-grouped folds let 38 % of test observations
  share their exact gray reference with training plants in the same bed row. Under bed-row
  grouping, the pre-treatment separation fell to 0.67 (row-cluster CI 0.61–0.72) but remained.
  This led to check A7.
- The design confound (treatment = bed) was known from the documentation, and the checklist
  declared it non-identifiable in advance.
- This is one prospective case study, not a general validation.

**Closest precedents for the individual checks:**
- **Same Analysis Approach.** Run the identical pipeline on design variables and control data
  (Görgen et al. 2018, *NeuroImage* 180:19–30, 10.1016/j.neuroimage.2017.12.083).
- **Negative-control outcomes** (Lipsitch et al. 2010, *Epidemiology* 21:383,
  10.1097/EDE.0b013e3181d61eeb).
- **Confounder-only baseline** (Zech et al. 2018, *PLoS Med* 15:e1002683,
  10.1371/journal.pmed.1002683).
- **Subject-wise restricted permutation** (Chaibub Neto et al. 2019, *npj Digit Med* 2:99,
  10.1038/s41746-019-0178-x).
- **Calibration hierarchy** (Van Calster et al. 2016, *J Clin Epidemiol*,
  10.1016/j.jclinepi.2015.12.005).
- **Plant ML.** A concurrent preprint proposes pre-training leakage and corpus checks for disease
  images (Xie et al. 2026, Research Square, 10.21203/rs.3.rs-11809096/v1, not peer reviewed). It
  does not cover design-matched negative controls or calibration. A placebo-like untreated
  control block was used univariately in UAV forestry imaging (Main et al. 2025, *Forests*
  16:1240, 10.3390/f16081240).

Each check has a statistical requirement and an interpretation rule. A result passes only the
checks it was actually subjected to. The others are reported as "not tested", not as passed.

## A. Evaluation validity: does the test boundary match the claim?

| Check | Requirement | Interpretation rule | Where it mattered |
|---|---|---|---|
| A1 Unit of analysis | Predictions, CIs and permutations at the biological unit (plant, pot), with repeated measures clustered | Row-level CIs on repeated measures are invalid | All datasets: 2–5 rows per plant |
| A2 Boundary ladder | Report random → plant → session/time → genotype/cultivar → experiment → laboratory, on the same rows | A claim of generalisation to boundary X needs a test across X | Potato-NW: 0.84 (plant) vs 0.48 (session) |
| A3 Paired contrasts | Differences between boundaries or modalities estimated on identical rows; the cluster bootstrap resamples whole biological units across all sessions/domains in which they recur; pre-specified contrasts multiplicity-corrected; p-values, if any, from a test (e.g. a paired unit-level prediction-swap test, which permutes the two protocols' predictions within units and is **not** a treatment-randomisation test), never from bootstrap tail proportions | Overlapping marginal CIs are not a test. A prediction-swap test assumes units are exchangeable; dependence between units (shared rows, references, beds) is not modelled. A paired CI excluding 0 is conditional on the observed domains and the saved out-of-fold predictions; it does not by itself generalise to new sessions or experiments when there are only 3–8 domains | Maize M1/M2 (confirmatory); Potato-NW modality × protocol interaction (post-hoc) |
| A4 Training-only selection | Model, hyperparameters and features selected inside training folds with the same boundary type | Selection that uses test folds can bias accuracy upward. This is a safeguard, not a finding: the project used training-only selection throughout and did not measure the bias | All nested runs (15-config grid) |
| A5 Structure audit | Every row predicted once; units disjoint across folds; each held-out fold contains one group | Automated check before any metric is read | 15/15 consolidation checks |
| A7 Shared-resource boundary (added after the E6 review) | Identify resources shared by different units (a calibration reference per row and run, a tray, a chamber, an imaging batch). Group by the connected components of the unit + resource dependency graph, report the exact train/test overlap under each protocol, and attach a sensitivity interval at the resource level | Unit-grouped folds can still let test units share a resource with training units, so unit-level CIs overstate independence. A reduction under resource-aware grouping shows that part of the accuracy depended on the shared resource | Sugar beet: 79/209 pre-treatment test rows shared their exact reference with training; bed-row grouping reduced pre-treatment B1 from 0.749 to 0.672 (Δ +0.077, row-cluster CI 0.024–0.116) |
| A6 Sensitivity of a null result | Report in-domain accuracy and the CI of the contrast; a formal power analysis or simulation if a minimum detectable effect is claimed | A non-significant contrast says only which effect sizes the CI excludes. Balanced accuracy can fall below chance, so in-domain accuracy − chance is **not** the maximum possible loss, and a CI bound is not a minimum detectable effect without a power analysis | Potato-CV: a Potato-NW-sized gap (0.37) was excluded; small gaps remain compatible |

## B. Biological validity: does the label mean what the claim says?

| Check | Requirement | Interpretation rule | Where it mattered |
|---|---|---|---|
| B1 Design-matched negative control | Same pipeline on a timepoint verified to precede treatment (or permuted labels respecting the design) | Above-chance accuracy at a verified pre-treatment timepoint is a demonstrated failure. If the timepoint is only treatment onset, or its timing relative to treatment is not documented, above-chance accuracy is a **diagnostic warning** (a confound or a very early response), and below-chance accuracy is an **unresolved finding** unless a permutation null shows it is extreme | Lettuce DAT 0 = treatment onset: 0.65–0.78 (warning); Maize day 0 (after V5): 0.39, permutation p 0.06–0.25 (unresolved). **Sugar beet (E6, prospective, verified pre-treatment): 0.749 (0.693–0.807) → demonstrated failure; post-review bed-row grouped 0.672 (row-cluster 0.605–0.722), still a failure** |
| B2 Metadata-only baseline | Predict the label from design and record metadata alone (bank, tray, date, record structure), with the **same model and the same folds and boundary** as the main model | If metadata alone matches the model, the model's accuracy cannot be attributed to plant state alone. It does not show that the model uses only metadata | Lettuce: metadata 0.67–0.78 under random and growout-held-out folds, similar to spectra |
| B3 Restricted permutation | Permute labels within design strata (block, bank set, genotype × date); report the share of rows in strata that contain both classes | A restricted test is informative only if a meaningful share of rows lies in mixed strata. A non-significant result from a nearly degenerate null means the test cannot separate treatment from the strata, not that the strata explain all the signal | Lettuce DAT 0: unrestricted p 0.033; restricted p 0.69 with only 11 % of rows in mixed strata (non-identifiable) |
| B4 Label physiology | Independent physiological measurement of the treatment effect per session | A label that is weak at some timepoints cannot be expected to be learned there | Potato-NW DAI 40 (g −0.45) |
| B5 Development dependence | Report accuracy per timepoint | Pooled accuracy hides sessions at chance | Potato-CV S1 0.50 → S5 0.74 AUC |
| B6 Provenance | Verify experiment dates, plant counts and protocols against the primary sources | Mislabelled years or protocols change what counts as independent | Potato-CV year (2022, not 2021); Krka 15 vs 14 |
| B7 Acquisition-nuisance baselines (added for E6, frozen before its data) | Same model and folds on nuisance channels only: calibration reference, background pixels, canopy size, within-block position | Above-chance accuracy at a verified pre-treatment time is a diagnostic warning that acquisition or layout carries label information. It does not identify which factor drives the main model | Sugar beet: gray reference alone 0.846 pre-treatment (0.808 for unseen bed rows); background 0.639 (0.627); canopy size 0.540 (0.534; no detectable discrimination, not proof of equal size); position 0.465 (about chance). Run the nuisance baselines under the shared-resource boundary (A7) as well |

## C. Representation validity: is the signal in the representation or in the shortcut?

| Check | Requirement | Interpretation rule | Where it mattered |
|---|---|---|---|
| C1 Cross-modality on identical rows | Compare modalities on the same units, under the same boundary, paired; report the modality × boundary interaction | A modality ranking can reverse between boundaries. A reversal in one dataset is not a general property of a modality | Potato-NW: spectra better within session, physiology across (interaction +0.33, post-hoc). **Maize (E5, pre-specified): not replicated**: interaction +0.03 (−0.12 to +0.19), no within-boundary spectral advantage to reverse |
| C2 Dimension control | Match feature dimensionality (e.g. fold-internal PCA-k, top-k bands) | Rules out a pure feature-count explanation for the reductions tried. It does **not** equalise model capacity or information content and does not identify a mechanism | Potato-NW: 3-dim spectra still fail across sessions |
| C3 Variance partition | Share of variance due to session, plant and treatment | Descriptive only. A large session share is neither necessary nor sufficient for a transfer loss in this project | Potato-CV: session 38 %, water 1 %, yet no detectable session gap |
| C4 Direction stability | Treatment direction (loadings, effect signs) compared across domains | Sign changes indicate a non-transferable representation | Potato-NW DAI 40 → DAI 10 inversion |

## D. Deployment validity: what information does deployment assume?

Each result is labelled with a tier. Results from different tiers are never compared without
the label.

| Tier | Target information used | Examples in this project |
|---|---|---|
| D0 Source-only | None | All headline protocols, M1, M2 |
| D1 Unlabelled target batch | Feature distribution of the target domain | E1 H5 transductive centring; M3 |
| D2 Known controls in target | Labelled controls only | R7 control-referenced normalisation |
| D3 Few-shot labelled target | k labelled units per class | R6 sparse testing; M4 intercept recalibration |
| D4 In-domain retraining | Labelled target data | Within-session protocols (P0w, Q0w) |

**Failure taxonomy (revised 2026-12-10).** Each unseen domain is described by separate tags,
which can combine:
- **ranking:** retained (AUC CI above 0.5), no ranking (CI includes 0.5), or reversal (CI below 0.5);
- **threshold instability:** a target-informed threshold beats 0.5 by ≥ 0.10 balanced accuracy
  (needs target labels, so it is diagnostic only);
- **actual prevalence change:** the true positive share differs between source (training) and
  target data by ≥ 0.20;
- **predicted-positive-rate discrepancy:** the share predicted positive differs from the true
  target prevalence by ≥ 0.20. This is a symptom; it is **not** evidence of a prevalence shift;
- **calibration-in-the-large offset:** |CITL| > 0.5 on the logit scale;
- **calibration slope:** reported with its CI, not tagged per domain.

An unqualified statement like "the ranking transfers but the threshold does not" is not
allowed. The classification is per domain, and the datasets disagree (see
[CALIBRATION_RANKING.md](CALIBRATION_RANKING.md)).

## Categories of evidence

Every result is reported in one of these categories, and never upgraded between them.

| Category | Meaning | Examples in this project |
|---|---|---|
| Demonstrated failure | A pre-specified check failed with an interval that excludes the null | Potato-NW P2 vs P1 session gap; Maize M1/M2 contrasts; sugar beet B1 pre-treatment control and unseen-bed cost |
| Diagnostic warning | A check flags a possible problem, but its premise is not fully verified | Lettuce DAT 0 (treatment onset, not verified pre-treatment); metadata-only baseline matching spectra |
| Unresolved finding | A result that is unexpected and not explained | Maize day 0 below chance (permutation p 0.06–0.25) |
| Non-identifiable effect | The design does not allow the effect to be separated from another factor | Lettuce treatment vs record structure; "session" in Potato-NW bundling time, development and acquisition |
| Check not performable | The data lack what the check needs | Plant-level checks on Weeds (no plant IDs); lettuce bank-set-held-out validation |
| Confirmatory vs exploratory | Confirmatory = pre-specified in a frozen plan and run once; everything else is exploratory or post-hoc and is labelled so | Confirmatory: E1 H1–H5, E2 R1, E3 L1–L3, E4 M1/M2, E5 interaction (pre-specified; spectra seen before), E6 all checks (prospective; one post-hoc sensitivity labelled). Post-review sensitivity: E6 reference-aware analyses (frozen 2026-12-12, after the audit and before fitting; not prospective). All plans are frozen internally (hashes in a private log); none was registered with an independent, publicly timestamped registry. Post-hoc: consolidation checks, the Potato-NW interaction, the lettuce metadata comparison, M1–M4 (all datasets inspected before) |

## Limitations of the framework

- **It was distilled from the same datasets it is illustrated on.** Those datasets are not
  prospective validation. One prospective application exists (E6); a single dataset with a known
  bed confound cannot establish general usefulness.
- B1 needs a timepoint verified to precede treatment, and many public datasets do not have one
  (neither the lettuce DAT 0 nor the maize day 0 is verified as strictly pre-treatment). B2 and
  B3 need design metadata, which the lettuce supplement lacked at the plant level.
- Uncertainty intervals are conditional on the observed sessions, growouts or genotypes and on
  the saved out-of-fold predictions. With 3 potato sessions, 3 lettuce growouts or 8 maize
  genotypes they do not quantify variation over new sessions or experiments.
- The thresholds in the failure taxonomy (0.10 bacc, 0.20 prevalence) are conventions fixed
  before analysis, not derived quantities.
- The checklist detects problems. It does not repair them, and passing it does not establish a
  mechanism.
