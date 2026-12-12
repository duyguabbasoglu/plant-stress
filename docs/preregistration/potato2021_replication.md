# Analysis plan — independent-experiment replication on the 2021 potato dataset (extension E2)

**Status: frozen before any spectrum of this dataset was downloaded, aggregated or modelled.**
Written 2026-12-09. Only the archive's file listing (ZIP central directories, 5 MB), one tile
header, the dataset description and the associated article (Lapajne et al. 2024, *Plants*
13:1918, doi:10.3390/plants13141918) had been read. The hypotheses were formed on the 2024
potato dataset and the weeds dataset, so this is a test on a **new experiment** — but from the
**same laboratory** (Agricultural Institute of Slovenia), with the same camera system. It is an
independent-experiment replication, **not** an independent-laboratory replication.
Deviations will be listed at the bottom.

## Dataset and verified design

Zenodo 10.5281/zenodo.7936850 (v0.1, CC BY 4.0), five ZIPs (60 GB) of 64 × 64 × 448
reflectance tiles (HySpex VNIR-1600 160 bands 410–988 nm + SWIR-384 288 bands 950–2500 nm;
ENVI BIP float32; background pixels set to 0 per the article, §2.3). Greenhouse 2021, two
cultivars (KIS Krka "KK", KIS Savinja "KS"), well-watered control ("K") vs water deficit ("S",
tensiometer-controlled, −0.05 to −0.07 MPa, sustained from week 5), five weekly imaging sessions.

Audit of the archive (`data/external/potato2021/OBSERVATION_AUDIT.md`, manifest
`observation_manifest.csv`):

* 9,718 tiles; per cultivar × treatment 3,217 / 2,772 / 1,742 / 1,987 — **identical** to the
  article's §2.4 counts, confirming K = control and S = drought and that the article analysed
  these same tiles.
* File name `A_B_C__L1_L2_L3__imaging-X__ID`: B is a **1-based** index into the labels L (0-based
  indexing yields nonsensical label sets). Every (session, raw image, object) has exactly one
  label, and every label occurs as exactly one object per session.
* 51 distinct labels; 47 occur in all five sessions. Four occur only early: KK-S-01, KS-K-15,
  KS-S-04 (sessions 1–2) and KS-S-12 (sessions 1–3). The article states 28 KK + 18 KS = 46
  plants planted. After removing the four early-only labels, KS has exactly 9 + 9 (matching
  14/9 per group); KK has 15 control + 14 drought = 29, one more than stated. The discrepancy
  cannot be resolved from the record or the article and is reported as such.
* Persistence of identity across sessions is supported by constant labels with a fixed
  cultivar-treatment-index structure and one object per label per session, but is not
  explicitly stated by the authors.
* Leaf water potential (article Appendix Tables A1/A2) is published for 8 + 8 plants per
  cultivar, but its labels do not match the imaging labels (e.g. KS-S-06/07/08 do not exist in
  the image archive; Table A2 labels both blocks "KS-S"; KK-S-01 has values after it disappears
  from the images). It is therefore **not joinable at plant level** and is not used as a target.
  At aggregate level it shows the deficit was physiologically expressed in every session
  (t-test p ≤ 0.029 in all 5 sessions, both cultivars).

## Observation unit and inclusion

* **Unit:** plant × session. **Primary set:** the 47 labels present in all five sessions
  (235 observations), so that unseen-plant × unseen-session protocols are defined.
  **Sensitivity set:** all 51 labels in every session where they occur (244 observations).
* **Tile sampling (to limit transfer to a few GB):** per plant-session, the tiles are sorted by
  slice index C and K = 4 are taken at evenly spaced positions (all tiles if fewer than 4). The
  rule is deterministic and does not look at pixel values. Article §2.4 states that tiles covering
  < 90 % of the plant's extent were already removed by the authors.
* **Aggregation:** per tile, the mean reflectance of non-zero (plant) pixels; per plant-session,
  the mean of its tile means. Tiles never cross split boundaries because only the aggregated
  plant-session row enters modelling. **Sampling sensitivity:** all analyses re-run with K = 2
  (the 1st and 3rd of the 4 sampled tiles) to check that conclusions do not depend on tile
  sampling.
* **Spectra:** primary VNIR (160 bands; 5 edge bands at each end dropped → 150), per-row SNV —
  the same representation as the 2024 potato analysis. Secondary VNIR+SWIR (SWIR 288 bands,
  5 edge bands dropped at each end, block-wise SNV).

## Task, models, selection

Water deficit vs control (binary). Same 15-configuration classical grid as the rest of the
repository (logistic regression, linear SVM, RBF SVM, PLS-DA, PCA+LDA), selected by inner CV
**on training rows only**, with inner splits of the same grouping type as the outer protocol
(`plant_stress.evaluation.potato.inner_splits`); stratification label = cultivar × treatment.
Majority-class baseline reported.

## Protocols

| ID | Train | Test |
|---|---|---|
| Q0 | random 5-fold over observations | held-out observations |
| Q0w | within-session 5-fold | same session |
| Q1 | plant-grouped 5-fold (all sessions of a plant together) | held-out plants |
| Q2 | leave-one-session-out (5 folds) | held-out session, plants recur |
| Q3 | forward: sessions ≤ k → session k+1 (k = 1..4) | next session |
| Q4 | unseen plant **and** unseen session (session × plant-fold) | held-out plants at held-out session |
| Q1c/Q2c | Q1 and Q2 within each cultivar separately | — |
| C1 | leave-one-cultivar-out (all sessions) | other cultivar |

## Pre-specified hypotheses and decision rules

* **R1 (primary replication):** the plant-grouped vs unseen-session discrepancy replicates:
  paired Δ = bacc(Q1) − bacc(Q2) on identical rows, VNIR, primary set; replication of the
  *direction* if the 95 % plant-cluster bootstrap CI excludes 0. Magnitude compared descriptively
  with the 2024 dataset (Δ = 0.367). A Δ whose CI includes 0 or is negative is reported as
  non-replication.
* **R2:** random vs plant-grouped: Δ = bacc(Q0) − bacc(Q1), expected small (2024: 0.029).
* **R3:** unseen plant + session (Q4) is not better than Q2 (paired Δ Q2 − Q4).
* **R4 (descriptive):** per-session Q2 accuracy and within-session AUC (is there a session with a
  ranking inversion?); per-cultivar results; C1 cross-cultivar transfer.
* **R5 (descriptive):** spectral variance share of session vs treatment vs plant (same
  orthogonal decomposition as `variance_partition.py`, plant within cultivar × treatment).
* All CIs: plant-cluster bootstrap, 2,000 resamples (stratified by session for pooled
  multi-session estimates). No multiplicity claim is made beyond R1, which is the single primary
  test.

## Deviations

**D0 (recorded before any spectrum was aggregated or modelled).** (a) Documentation only: the
audit referred to above is `data/external/potato2021/README.md`; the manifests are
`data/external/potato2021/data/{tile_manifest_all,tile_selection,observation_manifest}.csv`
(git-ignored, rebuilt by `scripts/08_potato2021.py --stage manifest`). (b) Inspecting the pixel
encoding of one tile showed that background pixels are **NaN in all bands**, not 0 as article
§2.3 states (9.4 % of that tile). The plant mask is therefore "finite in all bands and not
all-zero". This was decided from the encoding of a single tile, not from any spectral or
label information. (c) The Zenodo range fetch was implemented by reading each member's local
header directly (CRC32-verified) instead of through `zipfile`, for memory reasons; this does not
affect the data.

## Amendment A1 — deployment-matched tiers (added 2026-12-09, before any spectrum of this dataset was aggregated or modelled)

Motivated by the literature review (objection that leave-one-session-out is a worst case when
real monitoring has in-session references). Fixed model for all arms, chosen without data:
SNV → StandardScaler → L2 logistic regression, C = 0.1, class-balanced (the middle setting of the
repository grid). For each held-out session s and each of 20 random draws (seed-fixed):

* **R6 sparse testing:** k = 3 plants per class (control, drought) from session s, all their
  rows of session s only, are added to the training data (all other sessions); evaluation on the
  remaining plants of session s. k = 0 is the same fixed model under plain Q2 on the same
  evaluation rows (paired).
* **R7 control-referenced normalisation:** no labelled target-session drought plants. The mean
  SNV spectrum of k = 3 control plants of session s is subtracted from every session-s row; for
  training sessions, each session's own control mean (all its control plants) is subtracted.
  Evaluation on the session-s plants not used as references. Requires knowing which plants are
  untreated controls in the new session (realistic for experiments with reference plants), so it
  is **not** unseen-session generalisation and is reported as a separate tier.

Report mean balanced accuracy and within-session AUC over draws, per session and averaged, with
paired differences to k = 0 on identical evaluation rows (bootstrap over plants within each draw,
summarised across draws). The same procedure is run on the 2024 potato dataset as an
**exploratory** analysis (that dataset has already been analysed).

## Deviation D1 — partial-tile read (added 2026-12-09, before any spectrum of this dataset was aggregated or modelled)

**Reason (throughput only).** Zenodo throttled the range requests to about 20 KB/s per connection
(about 200 KB/s in total with 4 connections). At that rate the 969 selected tiles (5.85 GB
compressed) would take more than 8 hours, and after many hours only 18 full tiles had arrived.

**Change.** Each tile is a 64 × 64-pixel, 448-band BIP raster stored as one deflate member. Only
the first **8 of the 64 raster lines** (512 of 4,096 pixels) of each selected tile are now
inflated (`N_LINES = 8` in `plant_stress.data.potato2021`). Everything else is unchanged: the
same 969 tiles (K = 4, with the K = 2 subset first), the same plant mask and per-tile mean, and
per-plant-session aggregation weighted by plant-pixel count. Tiles whose first 8 lines contain no
plant pixel contribute nothing (as for empty tiles before).

**Consequences.** (a) Inflating a prefix means the member's CRC32 cannot be verified; the
inflated byte count is checked instead. (b) The spatial sample within each tile is a contiguous
top strip rather than the whole tile, so within-tile spatial heterogeneity is undersampled; the
number of tiles per plant-session (the main sampling unit) is unchanged. (c) Check: on the one
tile compared before this deviation was written, the prefix and full-tile mean spectra correlated
at r = 0.9999 over the VNIR bands (800 nm reflectance 0.658 vs 0.632). The 18 full tiles already
fetched are kept in `private/e2_fulltile_backup/` and will be compared with their prefix versions
(spectral correlation, mean absolute difference); the result is reported with E2.
This is a documented deviation from the frozen sampling and is stated in every E2 table caption.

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

**Affected:** "stratified by session for pooled" estimates now use whole-plant resampling across
sessions. The R1 verdict (not replicated) is unchanged. The E2 report's power statement ("a gap can
be at most Q1 − 0.5") was wrong and is withdrawn there; it was never part of this plan.
