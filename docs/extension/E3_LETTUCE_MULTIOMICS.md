# Extension E3: spectra vs transcriptome vs metabolome across independent lettuce growouts

> **Update 2026-12-10 (E6).** The concern raised here (treatment-group separation at treatment onset) was tested prospectively on a dataset with a *verified* pre-treatment window (ADA 2025 sugar beet). There the future treatment group was predictable before treatment, at 0.749 (0.693–0.807). See [E6_SUGARBEET_PROSPECTIVE.md](E6_SUGARBEET_PROSPECTIVE.md). This does not change the lettuce conclusion, which stays a diagnostic warning.

- **Plan:** [`../preregistration/lettuce_multiomics.md`](../preregistration/lettuce_multiomics.md). It was frozen before any model was fitted; the SHA-256 is in the private freeze log.
- **Code:** `src/plant_stress/data/lettuce.py`, `src/plant_stress/evaluation/lettuce.py`.
- **Tests:** `tests/test_lettuce.py`.
- **Tables:** `outputs/tables/lettuce/`.
- **Data notes:** [`../../data/external/lettuce_kandpal2026/README.md`](../../data/external/lettuce_kandpal2026/README.md).

```bash
PYTHONPATH=src python scripts/09_lettuce_multiomics.py --stage fetch     # ~25 MB, MD5-checked
PYTHONPATH=src python scripts/09_lettuce_multiomics.py --stage run       # ~10 min, CPU
PYTHONPATH=src python scripts/09_lettuce_multiomics.py --stage posthoc   # post-hoc bank tables
```

## Why this dataset

This is the only openly licensed dataset found in the search with **hyperspectral imaging,
RNA-seq and metabolomics on the same plants** under a drought/control contrast. It comes from a
**different laboratory** (NASA Kennedy Space Center / USDA), crop, imaging system and growth
facility than every other dataset in the repository. That makes it the project's only
**independent-laboratory** test. The Potato-CV dataset (E2) is an independent *experiment* from
the same group as the Potato-NW dataset.

Limits that shape every conclusion below:

- Sampling is destructive, so there are no repeated plants and no sessions. The "shift" tested is
  between **growouts** (independent experimental batches), not between imaging sessions of the
  same plants.
- There are only three growouts, so growout-level variation rests on n = 3.
- The spectra are per-plant median spectra supplied by the authors. Our pipeline did no
  segmentation.

## Results (DAT 5 + DAT 14, 102 plants; bootstrap over plants stratified by experiment, 95 % CI)

Balanced accuracy. Chance = 0.5.

| Modality | L-R random | L-W within-experiment | L-E leave-one-experiment-out |
|---|---|---|---|
| VNIR spectra (172 bands, SNV) | 0.791 (0.711–0.861) | 0.785 (0.712–0.854) | 0.718 (0.637–0.797) |
| Metabolome (677, log2) | 0.951 (0.905–0.990) | 0.924 (0.868–0.971) | 0.876 (0.817–0.933) |
| Transcriptome (2,503 unique rows) | 0.954 (0.914–0.990) | 0.981 (0.953–1.000) | 0.877 (0.812–0.933) |

Paired contrasts on identical rows:

| Contrast | Δ | 95 % CI | Frozen rule |
|---|---|---|---|
| **L1** spectra: random − held-out growout | 0.073 | −0.009 to 0.155 | CI includes 0: loss **not demonstrated** |
| metabolome: random − held-out growout | 0.075 | 0.023 to 0.128 | loss demonstrated |
| RNA: random − held-out growout | 0.076 | 0.030 to 0.131 | loss demonstrated |
| **L2** [spectra loss] − [metabolome loss] | −0.002 | −0.102 to 0.102 | **no difference** |
| **L2** [spectra loss] − [RNA loss] | −0.003 | −0.100 to 0.091 | **no difference** |
| metabolome − spectra, held-out growout | 0.159 | 0.065 to 0.253 | omics higher accuracy |
| RNA − spectra, held-out growout | 0.160 | 0.062 to 0.258 | omics higher accuracy |

Per growout, under L-E (the held-out experiment is the test set):

| Held-out experiment | Spectra | Metabolome | RNA |
|---|---|---|---|
| 7 (n = 36) | 0.861 | 1.000 | 0.944 |
| 8 (n = 30) | **0.514** | 0.778 | 0.833 |
| 9 (n = 36) | 0.778 | 0.861 | 0.861 |

Experiment 8 is hard for spectra **even within the experiment**: L-W 0.486 and L-R 0.583. Under
L-E, spectra predicted only 27 % of its plants as drought (5 of 18 drought plants recalled).
Spectra also degrade from DAT 5 to DAT 14 under L-E, from 0.815 to 0.595. The omics stay at
0.85–0.89 at both time points.

**L3 negative control: failed.** DAT 0 is the day of **treatment onset** (water withholding
starts at DAT 0; the drought setpoint is reached by DAT 5). The frozen plan treated DAT 0 as a
negative control on the assumption that the drought group was not yet stressed, so spectral
drought-vs-control accuracy should be near chance. Whether DAT 0 imaging and sampling preceded
the start of withholding on that day is **not stated** in the article, so DAT 0 is not verified
as strictly pre-treatment (corrected 2026-12-10; earlier versions called it "pre-treatment").
Results on 54 plants:

| Protocol | Balanced accuracy, 95 % CI |
|---|---|
| L-R | 0.648 (0.519–0.767) |
| L-W | 0.685 (0.577–0.796) |
| L-E | **0.778 (0.665–0.885)** |

The random-split CI lies entirely above 0.5, so the frozen rule flags a possible
**non-physiological confound**. (If DAT 0 records were taken after withholding began, a very
early physiological response is a second, less likely explanation; it cannot be excluded.)
Accuracy is *highest* when a whole growout is withheld, so the DAT 0 separation is reproducible
across growouts.

## Post-hoc: imaging/chamber bank is confounded with treatment

This analysis was **not pre-specified**. It was done after L3 failed.

The spectra tab records, for each plant, which banks contributed to its median spectrum
(`B_levels`). The tables are `posthoc_bank_by_treatment.csv` and
`posthoc_bank_confound_summary.csv`.

- **Experiments 7 and 8, DAT 0 and DAT 5:** 100 % of plants have a bank set that occurs in only
  one treatment. Bank B4 contributes to 67 % of drought plants and to no control plant. The same
  bank-to-treatment assignment recurs in both growouts.
- **Experiment 9:** partly mixed. 67 % of plants are in a treatment-pure bank set, and B4
  contributes to 33 % of controls and 67 % of drought plants.
- **DAT 14:** mixed (33 % treatment-pure) in experiments 7 and 9. Experiment 8 remains
  treatment-pure.

A location/handling layout that repeats across growouts explains both observations. It
explains why spectra separate the groups at treatment onset (DAT 0). It also explains why holding
out a growout does not remove that separation: the confound is *replicated by design*, so
growout-held-out validation cannot detect it.

We cannot tell from the files whether banks differ in light, temperature, or imaging geometry. The
bank-treatment structure is an observation; its causal role is **not established**.

## Consolidation design checks (post-hoc, 2026-12-09)

Code: `lettuce_design_checks()` in `src/plant_stress/evaluation/consolidation.py`. Table:
`outputs/tables/consolidation/lettuce_design_checks.csv`. Fixed L2 logistic regression,
stratified 5-fold cross-validation, no model selection.

**What the article says about timing and layout (Kandpal et al. 2026, §2.1, verified):**
- All plants were held at about 45 % VWC until treatment initiation at DAP 14 = DAT 0.
- The drought setpoint (20 % VWC) was reached within four days (DAT 5).
- DAT 0 is therefore the day treatment began. Whether DAT 0 imaging and tissue sampling preceded
  the setpoint change on that day is not stated.
- **Each of the four banks held 6 control and 6 drought plants, with control and drought trays
  spatially alternated.**

**Consequence for the bank observation.** Physically, both treatments were in every bank. The
treatment-pure `B_levels` sets therefore cannot describe plant positions. They describe which
banks' data were summarised into each sample record. The confound is better called a
**record-structure confound**: how a sample's spectrum was assembled differs systematically by
treatment. A location effect remains possible but is not implied. This corrects the earlier
"location/handling layout" wording above.

| Check | Set | n | Result |
|---|---|---|---|
| Metadata only (bank multi-hot + number of banks) → treatment | DAT 0 | 54 | **0.722** |
| Spectra → treatment | DAT 0 | 54 | 0.648; unrestricted permutation p = 0.033 |
| Spectra, null permuted within experiment × bank set | DAT 0 | 54 | null mean 0.661, p = 0.69 (only 11 % of rows lie in treatment-mixed strata) |
| Metadata only → treatment | DAT 5 + 14 | 102 | **0.784** |
| Spectra → treatment | DAT 5 + 14 | 102 | 0.777 |
| Spectra → one vs two banks summarised, controls only | DAT 0 | 27 | 0.528, p = 0.42 |
| Same | controls, all DAT | 75 | 0.793, p < 0.003, but the number of banks is determined by DAT (all DAT 14 records come from one bank), so this is uninterpretable |

**Findings:**
- Record metadata alone predicts treatment about as well as the spectra under stratified
  5-fold CV, at DAT 0 and at DAT 5/14.
- The restricted permutation (labels permuted only within experiment × bank-set strata) is
  **nearly degenerate**: 89 % of rows lie in treatment-pure strata, where permuting changes
  nothing. Its non-significant result (p = 0.69) therefore has almost no power and does **not**
  show that record structure explains all of the spectral information. It shows only that the
  test cannot separate the two.
- **Verdict (corrected 2026-12-10): in these files, treatment and record structure cannot be
  reliably separated** for the spectra at DAT 0 and DAT 5. Within-bank-set comparisons and leave-bank-set-out
  validation are not possible, because almost no bank set contains both treatments. Spatial
  sensitivity analyses need plant positions, which the supplement does not provide. Plant-level
  bank and tray IDs would have to come from the authors.
- The omics comparison (+0.16 over spectra in unseen growouts) is not directly affected by the
  spectral record structure, because the omics are measured on tissue. But it rests on the same
  plants and timepoints, the omics have no DAT 0 drought samples to serve as a negative control,
  and the omics matrices were preprocessed upstream by the authors (below).

### Metadata-only vs spectra under identical boundaries (post-hoc, 2026-12-10)

Requested by the independent review. Same fixed L2 logistic regression and the **same folds**
for every feature set (`lettuce_metadata_vs_spectra()`;
`outputs/tables/consolidation/lettuce_metadata_vs_spectra.csv`). Point estimates only (no CIs;
n = 54–156 plants, 3 growouts).

| Set | Boundary | Metadata only | Spectra | Spectra + metadata |
|---|---|---|---|---|
| DAT 0 (n = 54) | growout held out | 0.667 | 0.741 | 0.759 |
| DAT 0 | stratified 5-fold | 0.722 | 0.648 | 0.722 |
| DAT 5 + 14 (n = 102) | growout held out | 0.733 | 0.719 | 0.740 |
| DAT 5 + 14 | stratified 5-fold | 0.784 | 0.777 | 0.863 |
| All DAT (n = 156) | growout held out | 0.689 | 0.733 | 0.751 |

- Record metadata alone (which banks were summarised into a record, and how many) reaches
  0.67–0.78 under **both** boundaries, including growout held out. The record structure is
  therefore replicated across growouts.
- Spectra and metadata reach similar accuracy. Adding spectra to metadata changes accuracy by
  −0.00 to +0.08. With 3 growouts and no CIs, these differences cannot be interpreted as spectral
  information beyond record structure, nor as its absence.
- Conclusion: **treatment and record structure cannot be reliably separated in the spectra of this
  supplement.**

### Upstream preprocessing by the dataset authors (not ours)

From the article (Kandpal et al. 2026, §2) and the supplied files:
- **Spectra.** Radiometric calibration with white/dark references after each scan and a reference
  panel for flat-field correction; plant pixels segmented by fluorescence thresholding; the
  supplement gives one **median** spectrum per plant record, assembled from the banks listed in
  `B_levels`. The authors' own models used range normalisation and moving-mean smoothing; the
  supplied medians appear to be reflectance before that step (not verified). **Our** preprocessing
  (SNV, model selection) is fitted on training folds only.
- **RNA-seq.** Article: STAR alignment, RSEM counts, edgeR; for integration, CPM > 1 filtering,
  logCPM and z-scoring. The supplied `mmc1.csv` holds 5,000 rows of continuous, non-integer
  values (about −7.5 to 8.7), consistent with a log-scale transform; the exact transform and how
  the 5,000 rows were chosen (e.g. on all samples, including test growouts) are **not stated**.
  If the rows were chosen by variance or treatment association across all samples, this is an
  upstream, cross-fold selection we cannot undo.
- **Metabolome.** Metabolon workflow with median normalisation, supplied untransformed. **Our**
  log2 transform, missing-value filtering and imputation are fitted on training folds only.
- **Batch correction.** Whether any experiment-wise (growout) correction was applied to the omics
  is not stated. Any such correction, or cross-sample feature selection, would favour the omics
  under the growout boundary.

## Interpretation

1. **Evaluation validity.** The growout boundary costs every modality about 0.07–0.08 balanced
   accuracy. For spectra the CI just includes zero. The losses are indistinguishable between
   modalities (L2). The potato result, a large loss under unseen sessions (Potato-NW: −0.367), is
   therefore **not** reproduced as a spectra-specific fragility in this independent-laboratory
   dataset. Two reasons, which cannot be separated here:
   - growouts with destructive sampling are a different kind of shift from repeated sessions of
     the same plants;
   - the potato effect may be specific to that system.
2. **Representation validity.** On the same plants, transcriptome and metabolome recognise drought
   in an unseen growout about 0.16 better than VNIR spectra. Higher accuracy alone does **not**
   show that the omics carry a more transferable *biological* signal: the omics were normalised
   (and possibly feature-selected) upstream across all samples, the spectra are entangled with
   record structure, and there is no DAT 0 drought omics control. The result is a difference in
   classification accuracy under this boundary, not a comparison of biological transferability.
3. **Biological validity.** The failed DAT 0 control, together with the metadata-only baseline
   (0.67–0.78 under both boundaries), means that the spectral accuracy at DAT 5/14 cannot be
   attributed to plant water status alone; treatment and record structure cannot be reliably
   separated. The omics cannot be checked
   the same way, because DAT 0 omics exist for controls only. They could carry the same location
   effect, through growth differences between banks.
4. **What this means for the paper.** E3 supports the methodological core of the project:
   accuracy without a design-matched negative control and an explicit shift boundary is not
   evidence of stress detection. It also adds a new point: **record structure that is replicated across
   experimental batches is not removed by batch-held-out validation**, so treatment and record
   structure cannot be reliably separated here. E3 does **not** support a claim
   that hyperspectral drought signatures are uniquely session- or batch-fragile.

## Deviations and caveats

- No deviation from the frozen plan. The bank analysis is post-hoc and labelled as such.
- Omics normalisation was done by the authors across all samples (see "Upstream preprocessing").
  Any experiment-wise correction or cross-sample gene selection they may have applied would favour
  the omics under L2.
- RNA: 2,497 exactly duplicated rows were dropped. Values were used as supplied, with no further
  normalisation.
- Selected models varied across folds (PCA-LDA, PLS-DA, linear models; see `selection.csv`). No
  single classifier drives the results.
