# Extension E4: independent-laboratory test of plant-grouped vs time-held-out evaluation (maize)

> **Update 2026-12-10 (E5).** The LI-6400 physiology of the TF-B104 and DR pots was analysed against the same spectra in a pre-specified matched-modality analysis. See [E5_MAIZE_PHYSIOLOGY.md](E5_MAIZE_PHYSIOLOGY.md).

- **Plan:** [`../preregistration/maize_vib_independent_lab.md`](../preregistration/maize_vib_independent_lab.md). It was frozen before any spectrum was modelled, and the SHA-256 is in the private freeze log. Post-execution notes are appended there.
- **Code:** `src/plant_stress/data/maize_vib.py`, `src/plant_stress/evaluation/maize_vib.py`.
- **Tests:** `tests/test_maize_vib.py`.
- **Tables:** `outputs/tables/maize_vib/`.
- **Data notes:** [`../../data/external/maize_vib2023/README.md`](../../data/external/maize_vib2023/README.md).

```bash
PYTHONPATH=src python scripts/10_maize_vib.py --stage fetch   # 12.9 MB, MD5-checked
PYTHONPATH=src python scripts/10_maize_vib.py --stage run     # ~5 min, CPU
```

## Why this dataset

The data come from VIB-UGent PHENOVISION in Belgium (Mertens et al. 2023, CC BY 4.0). They differ
from every other dataset in this repository in **laboratory, country, crop, platform and camera**.

The design:
- 288 pots, one plant each: 8 maize inbreds × control / drought, 18 pots per cell.
- VNIR spectra, 194 bands, per-plant mean of the "intermediate light" class.
- Each pot is imaged on 1–12 dates between March and June 2019.

Drought starts at each plant's V5 stage, so the data give persistent plant IDs, repeated
acquisitions, a genotype axis and a built-in pre-stress time point (day 0 = drought onset).

These are **not** discrete sessions as in the potato data. Each calendar week mixes plants at
different days after drought onset. The time boundary tested here is therefore an
acquisition-period boundary inside one continuously imaged experiment.

## Results

Primary set: day ≥ 5 after drought onset, 942 pot-dates, 288 pots. CIs are pot-cluster bootstrap
95 % intervals, stratified by genotype. Each pot belongs to one genotype, so each pot is resampled
with all of its dates; the 2026-12-10 clustering correction did not change these intervals. They
are conditional on these 8 genotypes and 9 week blocks and on the saved predictions; they do not
describe new genotypes or new experiments.

| Protocol | What is unseen at test | Balanced accuracy | AUC |
|---|---|---|---|
| M-R random rows | nothing (leakage reference) | 0.858 (0.833–0.883) | 0.928 |
| M-P pot-grouped | the plant | 0.859 (0.830–0.886) | 0.923 |
| M-W week held out | the acquisition week (same pots seen at other weeks) | 0.810 (0.782–0.838) | 0.895 |
| M-WP week + pot held out | plant and acquisition week | 0.781 (0.752–0.813) | 0.857 |
| M-G genotype held out | the genotype | 0.777 (0.746–0.811) | 0.840 |

Macro-F1 equals balanced accuracy to within 0.001 for all five protocols.

Paired contrasts on identical rows (Holm correction over M1 and M2). Corrected 2026-12-10: the
p-values come from a paired pot-level prediction-swap test (5,000 random swaps of the two
protocols' out-of-fold predictions, whole pots at a time). Earlier versions reported "< 0.001"
from bootstrap tail proportions equal to 0, which are not p-values. The CIs remain the primary
evidence.

*Terminology clarified 2026-12-12:* this is **not** a treatment-randomisation test; labels and
treatment assignment are never permuted. Its null hypothesis is that the two protocols'
predictions are exchangeable within each pot. Pots are assumed exchangeable with each other, and
dependence between pots (shared trays, dates or imaging conditions) is not modelled. The p-value
is conditional on the observed pots, genotypes and weeks.

| Contrast | Δ | 95 % CI | Holm p (prediction-swap test) |
|---|---|---|---|
| **M1** P − WP (time + plant boundary) | **0.078** | 0.053 to 0.103 | 0.0004 |
| P − W (time boundary only) | 0.050 | 0.026 to 0.075 | — |
| **M2** P − G (genotype boundary) | **0.082** | 0.056 to 0.108 | 0.0004 |
| M5 R − P (plant leakage) | −0.002 | −0.020 to 0.016 | — |

The unadjusted prediction-swap p-value for M1 and M2 is 1/5,001 = 0.0002, the smallest value
attainable with 5,000 permutations (no permutation reached the observed difference). The
secondary P − W contrast has p = 0.0004 (not multiplicity-corrected).

Sensitivity set, day ≥ 10 (target water content reached; 858 rows):

| Contrast | Δ | 95 % CI |
|---|---|---|
| P − WP | 0.063 | 0.037 to 0.090 |
| P − G | 0.059 | 0.032 to 0.087 |
| R − P | 0.030 | 0.008 to 0.051 |

Per genotype under M-G:
- Well recognised in an unseen genotype: OH43 0.92, MS71 0.91, NC358 0.83 and B104 0.81.
- Poorly recognised: TX303 0.61, TZi8 0.69 and W153R 0.70.

TX303 and TZi8 are the two genotypes the article reports as having the *strongest* thermal drought
response. Their spectral drought signature is the least transferable from other genotypes.

**M4 (TF → DR experiment, same laboratory, descriptive).**
- Balanced accuracy 0.613 (0.545–0.678); 27 % of DR pot-dates are predicted drought.
- The share predicted drought rises **monotonically with drought severity**: WW 0.08, WD 1.6 g g⁻¹
  0.10, WD 1.4 0.20, WD 1.0 0.31, WD 0.8 0.52.
- The model ranks severity correctly in a new experiment but its decision threshold does not
  transfer. WD 1.4 is the same target as the TF drought level, yet only 20 % of those pot-dates are
  called drought. This is the same "correct ranking, shifted threshold" pattern found for
  physiology across sessions in the Potato-NW data (E1 audit A6).

**M3 negative control (day 0, drought onset; 111 pot-dates).**
- Balanced accuracy is **0.360 (0.276–0.447), below chance**, and AUC is 0.343.
- The frozen rule flags only above-chance accuracy, so no confound is flagged.
- *Post-hoc* label-permutation null (100 permutations of treatment between pots within genotype,
  same nested pipeline and folds): mean 0.496, 95 % range 0.405–0.612. The observed 0.360 is below
  all 100 permuted values.
- So the day-0 spectra carry treatment-associated structure that the pipeline systematically
  inverts. Treatments are balanced across day-0 dates and genotypes, so we have no design
  explanation.
- One candidate: "day 0" may not be strictly pre-treatment for every plant (V5 scoring and the
  first withheld watering may differ by a day). This was not tested and is unresolved.
- **Consolidation audit (2026-12-09, post-hoc; `outputs/tables/consolidation/maize_day0_audit.csv`).**
  - Score orientation is correct: the same score gives AUC 0.923 for drought at day ≥ 5.
  - Day 0 = days after V5, the article's drought start. 9 of 101 pots are coded day 0 on two
    dates one week apart (111 rows), so day 0 is not one image per pot.
  - Acquisition time of day does not differ by treatment at day 0 (Mann–Whitney p = 0.76).
  - A fixed L2 logistic regression, with no model selection, gives 0.387 on all rows. Under
    exchangeable nulls (pots permuted within genotype, or within genotype × first day-0 date) it
    sits at p ≈ 0.06–0.08. With one row per pot it gives 0.434, p ≈ 0.25.
  - **The inversion is therefore fragile.** It is clear under the nested-selection pipeline, weak
    with a fixed model, and absent once the duplicated pots are reduced to one row each. It
    remains an **unexplained anomaly, not an established effect**, and it is not interpreted
    biologically.
  - A known statistical mechanism is a candidate: cross-validation with linear classifiers on
    small, balanced, stratified samples gives systematically below-chance accuracy under the null
    (Jamalabadi et al. 2016, *Hum Brain Mapp* 37:1842; Görgen et al. 2018, *NeuroImage*
    180:19–30). Our permutation nulls are centred below 0.5 (0.47–0.48), which is consistent
    with this. The nested estimate (0.360) lies beyond that null, while the fixed-model estimates
    do not. This explanation is not established.
- Consequence: day 0 does **not** serve as the clean pre-stress null intended. It neither shows nor
  excludes a location confound.

## Interpretation

1. **Evaluation validity replicates in direction, not in magnitude.** In an independent
   laboratory, both held-out time and held-out genotype reduce accuracy significantly, by about
   0.05–0.08. Accuracy stays high (≈ 0.78). The Potato-NW gap (0.367, to chance) is not
   reproduced. Plausible reasons:
   - continuous imaging, so every week contains many developmental stages and the model sees
     similar acquisition conditions;
   - a sustained drought held at a fixed soil water content, rather than an acute deficit;
   - an automated cabin with fixed illumination and distance correction.

   These explanations are *not tested*.
2. **Holding out a genotype and holding out a time block cost a similar amount of balanced
   accuracy** (M2 0.082 vs M1 0.078, CIs overlapping). Similar accuracy losses do not imply a
   similar mechanism: the genotype loss is concentrated in TX303, TZi8 and W153R (0.61–0.70),
   the genotypes with the strongest drought responses in the article, while the time loss is
   spread across blocks. This is relevant to a genomics follow-up: there is a
   measurable genotype-transfer problem for spectral drought models. With only 8 inbreds and no marker data in the record, it cannot say whether
   genomic relatedness predicts the failure.
3. **The plant boundary costs nothing here** (R − P ≈ 0 at day ≥ 5). Random row-level splitting is
   not the main risk in this design. The time, genotype and experiment boundaries are.
4. **Cross-experiment transfer shows ranking without calibration.** This sharpens the deployment
   argument: a model can carry correct drought ordering into a new experiment while its fixed
   threshold fails.
