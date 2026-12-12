# Extension B: prospective test of the validity checklist on ADA 2025 sugar beet

## Status and freeze

- Written 2026-12-10, **before any file of this dataset was downloaded**.
- The SHA-256 is recorded in the private freeze log.
- The dataset played no part in developing the checklist
  ([../extension/EVALUATION_FRAMEWORK.md](../extension/EVALUATION_FRAMEWORK.md)). It is the first
  test of the checklist on data it was not built from.
- Execution needs the user's approval of the download (below).

## Why this dataset (selection fixed before any data were seen)

Two tier-A candidates were compared on metadata only.

| | ADA 2025 sugar beet (osnaData 10.26249/FK2/PK9YDR) | Rice salinity (Dryad 10.5061/dryad.2jm63xsrm; Zenodo 6515000) |
|---|---|---|
| Laboratory | Osnabrück / DFKI (new to the project) | TTU / UNL (new) |
| Plants, IDs | 216; ID = bed + grid position, one archive per plant | 60; genotype-treatment-replicate key over 18 days |
| Verified pre-treatment imaging | **Yes.** Imaging 5×/day from 12 Aug (emergence); irrigation of W2/W3 stopped 3 Sep 11:00 | **No.** Salt was applied at the start of imaging (day 1 at EC 4.5, day 2 at EC 9 dS m⁻¹) |
| Calibration | Raw uint8 cubes; gray reference per plant row and run, plus dark reference | 8-bit band PNGs, "no further processing" |
| Boundaries available | Plant, day, run hour, deficit bed (W2 vs W3) | Plant, day, genotype |
| Known design issue | Treatment = bed (one control bed W1) | Unknown positions |

**Choice: ADA 2025.**
- It is the only candidate where check B1 (a verified pre-treatment control) can be run.
- Its treatment-bed confound is exactly the situation the checklist is meant to diagnose.
- Rice is the fallback if ADA 2025 cannot be accessed within the download budget.

Facts were verified from the dataset README, `docs/data_files.md` and `docs/data_notes.md`
(GitHub `pippowell/ada2025`) on 2026-12-10:
- Seeded 4 Aug 2025, single variety; checkerboard in 3 beds × 72 pots.
- W1 control; W2/W3 deficit from 3 Sep 11:00 to 15 Sep (recovery afterwards).
- Runs at 06, 09, 12, 15 and 18 h; early and late runs are often dark.
- HSI exposure is set once per run; the gray reference is shared by a plant row within a run.
- The HSI 15 h slot has no missing scheduled runs between 25 Aug and 14 Sep.
- Neighbouring pots appear at the image edges.

Not verified until download:
- per-plant archive contents;
- HTTP range-read support;
- actual cube counts.

## Download budget (requires approval before execution)

- **Subset:** HSI cubes `hsi_000.jp2` + `hsi_000.json`, 15 h run (re-runs within ±1 h count),
  all 216 plants.
  - Pre-treatment window: 25 Aug – 2 Sep (9 days).
  - Stress window: 4 – 14 Sep (11 days).
  - 20 days × 216 = 4,320 cubes, about 15–25 GB, if the server allows range reads inside the
    per-plant ZIPs.
- **Fallback if range reads are refused:** 24 plants per bed, drawn by a fixed seed (20261210)
  before any image is opened: 72 archives, about 60–70 GB.
- Without approval of either option, nothing is downloaded.

## Fixed preprocessing (decided now)

1. Reflectance: C = (R − D) / (W·m − D), using `reference_spectrum` (W), `reference_multiplier`
   (m) and the provided `black_reference.npy` (D).
2. Central 128 × 128 px window, to limit neighbouring pots.
3. Plant pixels: NDVI > 0.4. NDVI uses mean reflectance at 660–680 nm and 790–810 nm.
4. Per-cube median spectrum over plant pixels.
5. Bands 400–1000 nm, SNV.
6. Cubes with fewer than 200 plant pixels are excluded. The count is reported per bed and day.
7. No quality filtering based on labels or results.

## Model (fixed)

StandardScaler + L2 logistic regression (C = 0.1, class_weight balanced). No model selection.
Label: deficit (W2 ∪ W3) vs control (W1).

## Naive analysis (what a typical study would report)

- **N0:** stress window, rows pooled, random 5-fold CV (row level), balanced accuracy.
- The naive conclusion is "spectra detect water deficit with balanced accuracy N0".

## Checklist analyses and their pre-specified interpretation

Every check is run as written, or classified "not performable" by the stated rule. All CIs come
from a plant-cluster bootstrap (whole plants across days, 2,000 resamples). They are conditional
on this experiment.

| Check | Analysis | Outcome → category (fixed now) |
|---|---|---|
| A2 boundary ladder | Stress window: N0 (rows) → plant-grouped 5-fold (A) → leave-one-day-out (B) → deficit-bed held out (C: train W1-half + W2, test W1-other-half + W3, and the reverse; W1 halves by fixed seed) | Reported as a ladder; a drop whose paired CI excludes 0 is a demonstrated boundary cost |
| **B1 pre-treatment control** (primary) | Same pipeline, plant-grouped, pre-treatment window | CI above 0.5 → **demonstrated failure** of the naive interpretation: the bed is separable before treatment, so stress-window accuracy cannot be attributed to deficit alone. CI includes 0.5 → no detectable pre-treatment separation |
| B1-referenced | Stress-window classifier on each plant's spectrum minus its own mean pre-treatment spectrum (D2-like plant referencing), plant-grouped | Accuracy above chance (CI) is evidence of a deficit-related change beyond the stable bed difference. It does not remove time-varying bed effects |
| B2 metadata-only | Bed identity predicts the label perfectly by design | **Non-identifiable at bed level**, declared now. Bed and treatment cannot be separated by any metadata baseline |
| B3 restricted permutation | Within-bed permutation would be degenerate (bed is pure) | **Not performable**, declared now. Replaced by B1 and B1-referenced |
| B4 label physiology | Turgor clips (9 per deficit bed, 3 in W1) and W3 RWC, descriptive by day | Reported only; too few plants for per-session tests |
| B5 development | Per-day balanced accuracy and AUC (plant-grouped), from 25 Aug to 14 Sep | Reported as a curve; no test |
| C3 variance partition | Share of spectral variance from bed, day and plant (per band, then median) | Descriptive only |
| D calibration | Leave-one-day-out probabilities: CITL, slope, the per-day taxonomy | Taxonomy tags as defined in the framework |

## Prospective predictions (stated now, scored afterwards; none is a success criterion for the data)

| Prediction (from the development datasets) | Scored as correct if |
|---|---|
| P1 Pre-treatment separation exists (bed/position/row-reference effects) | B1 CI lower bound > 0.5 |
| P2 A time boundary costs accuracy in the stress window | Paired (A − B) CI excludes 0, A > B |
| P3 A deficit signal survives plant referencing | B1-referenced CI lower bound > 0.5 |
| P4 The naive N0 exceeds the plant-grouped accuracy A | Paired (N0 − A) CI excludes 0 |

## What counts as evidence about the checklist

- **Applicability:** every check above is either run or "not performable" by its stated rule,
  with no post-hoc decisions. Any deviation is recorded in an amendment section with its date.
- **Informativeness:** the checklist is informative on this dataset if at least one check
  changes or qualifies the naive conclusion by its pre-specified rule. If no check does, that is
  reported as the checklist adding nothing here.
- Predictions P1–P4 are scored and reported whatever the outcome.
- A single dataset cannot validate the checklist. The result is one prospective case study.

## What will not be done

No other runs, windows, masks, models or labels will be tried before these results are reported.
The recovery window (16–22 Sep) is not analysed.

## Fallback: rice salinity (only if ADA 2025 is not accessible)

- Same structure, with protocols plant / day / genotype.
- B1 is **not performable**: there is no pre-salt imaging.
- An amended plan would be frozen before any rice data are opened.

---

## Amendment B-1 (2026-12-10, written before any drawn archive was downloaded or any plant image was analysed)

**What was seen before this amendment.**
- The dataset README, `docs/data_files.md`, `docs/data_notes.md` and the osnaData file inventory
  (216 HSI archives, MD5 per file, terms of use CC BY 4.0).
- To test range reads, one archive (`hsi_W1_A2.zip`) was transferred. Its listing (221 runs) and
  the shape and JSON keys of one cube outside both windows (12 Aug, 06 h) were inspected to
  verify the format. W1_A2 is not in the draw below; the file was deleted and is not analysed.

**1. Download.**
- The server ignores HTTP range requests and returns whole archives, so the 15–25 GB per-cube
  subset is impossible.
- The plan's fallback (24 plants per bed, about 68 GB) exceeds the approved transfer of
  15–25 GB. Within the approval, the subset is the **first 8 plants of each bed** in the
  fallback's own seeded order. The order was computed from plant IDs only:
  - IDs sorted by row letter, then column;
  - one `numpy.random.default_rng(20261210)` used for `permutation(72)` in the order W1, W2, W3.
- That is 24 archives, about 22.8 GB:
  - **W1 (control):** P1, F1, F3, H5, Q6, F5, N1, D3;
  - **W2 (deficit):** Q6, R5, N1, D1, Q8, P7, M4, P5;
  - **W3 (deficit):** K2, P7, B5, R1, C4, C2, K4, F7.
- The next 16 per bed in the same order are reserved for an extension. It will only be
  downloaded if the user approves the extra transfer, and it would rerun this pipeline unchanged
  and report both sizes.
- Environmental files are downloaded without the 1.5 GB `Plant Images.zip`.
- Every archive is MD5-verified. Only the hour folders used below are extracted for 25 Aug –
  14 Sep, and the archive is then deleted.
- Thermal (114 GB, about 0.5 GB per plant) does not fit within the approval. **Thermal checks are
  "not testable within the approved budget".**

**2. Run selection.** For each plant and date: the 15 h folder; if absent, 16 h; if absent, 14 h.
Missing plant-dates are reported, not imputed.

**3. Pre-treatment and stress windows (unchanged).**
- Pre-treatment: 25 Aug – 2 Sep.
- 3 Sep is excluded from both windows (cut-off at 11:00, so the 15 h run is 4 h after it).
- Stress: 4 – 14 Sep.
- B5 covers 25 Aug – 14 Sep.

**4. Units and splits.**
- The unit is the plant (bed + grid position). Plants are nested in beds.
- Plant-grouped folds: StratifiedGroupKFold(5, shuffle, seed 20261210), stratified by label.
- W1 halves for check C: draw positions 1–4 vs 5–8.
- Bootstrap: 2,000 plant-cluster resamples, stratified by bed (units nested), each plant with all
  of its days. CIs are conditional on these 24 plants, 3 beds and these days. They are not CIs
  for new beds or seasons.

**5. Added checks (requested by the user on 2026-12-10, fixed now, before any result).** Same
pipeline and model (StandardScaler + L2 LR, C = 0.1, balanced), no tuning.

| ID | Check | Analysis | Pre-specified reading |
|---|---|---|---|
| A2-D | Joint unseen plant + unseen day | Stress window. For each day d and plant fold k: train on days ≠ d and plants ∉ k; test day d, plants ∈ k | Joins the ladder; paired vs A |
| A2-F | Forward chronological | Stress window. For each test day d from 7 to 14 Sep: train on all plants' stress days before d; test day d (plants seen) | Descriptive curve; pooled bacc with CI |
| B2-pos | Within-bed position only | Features: row index and column number within the bed (no bed identity) | Expected about chance. Above chance (CI) is a diagnostic warning about layout imbalance in the subset |
| B2-bed | Bed identity | Perfect by construction | **Non-identifiable** (declared, as before) |
| B6-ref | Acquisition nuisance: gray reference only | Features: the cube's gray reference spectrum W, divided by its mean (shared per plant row and run) | Pre-treatment CI above 0.5 → acquisition and position structure carries label information (diagnostic warning) |
| B6-bg | Background only | Median SNV spectrum of non-plant pixels (NDVI < 0.2) in the central window | Pre-treatment CI above 0.5 → pot, soil or neighbour background carries label information. In the stress window soil drying is expected and is not a nuisance; descriptive there |
| B6-size | Canopy size only | Plant-pixel count (NDVI > 0.4) in the central window | Pre-treatment CI above 0.5 → pre-existing size differences between beds (a group difference, not stress) |
| D-tgt | Target information | Source-only: leave-one-day-out (stress window). Unlabelled target plant history: B1-referenced. Target-labelled: oracle threshold per day, diagnostic only | Reported in separate columns; never mixed |

**6. Statuses.** Each check gets exactly one status: supported, failed, diagnostic warning,
inconclusive, non-identifiable, not applicable, or not testable with available data or budget.

**7. Multiplicity.**
- B1 is the single primary test.
- P2 and P4 (paired boundary contrasts) are Holm-corrected as one family of two, with p from a
  plant-level paired randomisation test (5,000 permutations).
- All other checks are descriptive intervals.

**8. Interpretation that is fixed regardless of the result.**
- Bed and treatment are perfectly confounded. No analysis here separates a bed effect from a
  deficit effect at bed level.
- Above-chance pre-treatment prediction shows that the groups were separable before treatment
  (a pre-existing difference or a design association). It does not show which sensor, position
  or biological factor causes it.
- Stress-window accuracy above the pre-treatment level, or B1-referenced above chance, is
  consistent with a deficit-related change, but time-varying bed effects remain possible.
- The confounding was known from the documentation before modelling. It is not a finding of
  the checklist.

## Amendment B-2 (2026-12-10, written after preprocessing QA on one control plant, before any check was run or any label was used)

QA covered three cubes of W1_P1: reflectance values and plant and background pixel counts. No
labels and no model were involved.

1. **Reference units.**
   - `reference_spectrum` is stored in raw DN (0–255), while the cube is scaled to [0, 1].
   - Following the authors' reader (hyperio, `_canonicalize_reference_for_unit_cube`), W is
     divided by 255 when its maximum exceeds 1.
   - This implements the frozen flat-field formula in consistent units; it is not a change of
     method.
2. **B6-bg minimum background.**
   - The canopy fills the central window as plants grow (W1_P1: 4,938 background pixels on
     25 Aug, 6 on 2 Sep).
   - B6-bg therefore uses only cubes with at least 200 background pixels (NDVI < 0.2), the same
     minimum as for plant pixels. Other cubes are dropped from B6-bg only, with counts reported.
   - If fewer than 5 plants per class remain in a window, B6-bg is "not testable" in that window.
