# Dataset Audit

Dataset: Brunnengraeber E., Cassidy T., Woodbridge D., Jani A.D., Sharma A.K.
(2026) *Handheld hyperspectral imaging dataset of annual sowthistle and little
mallow under abiotic stress for machine learning.* **Data in Brief** 66:112858.
doi:[10.1016/j.dib.2026.112858](https://doi.org/10.1016/j.dib.2026.112858) ·
Data: Zenodo [10.5281/zenodo.17398082](https://doi.org/10.5281/zenodo.17398082)
· Dataset licence CC BY 4.0 (Zenodo record metadata); article licence
CC BY-NC-ND 4.0 · Funded by USDA NIFA 2024-67022-42531.

Everything below was verified against the archive itself, not taken from the
article. Reproduce with `python scripts/01_prepare_data.py --stage products` then
`--stage metadata`; machine-readable outputs are in `data/processed/metadata.csv`
and `outputs/tables/data_audit/`. Sections 1–9 are the original (V1) audit of the
processed products; section 10 adds the findings from the masked-cube audit and the
consolidated list of integrity issues carried into the final analysis.

---

## 1. How the data were obtained

The Zenodo record is a **single ZIP of 43,153,956,305 bytes (43.2 GB)**
containing 7,865 entries. Zenodo honours HTTP range requests, so rather than
downloading and extracting ~94 GB, we read the ZIP central directory remotely
(2 requests, 1.9 MB) and extracted only the processed products needed for
image-level modelling: **1,450 files, 2.45 MB**. Every extracted file was
verified against the CRC32 recorded in the central directory.

Archive contents by type:

| Type | Files | Uncompressed |
|---|---:|---:|
| `.dat` ENVI reflectance cubes | 240 | 51.34 GB |
| `.raw` sensor + white/dark reference | 720 | 25.77 GB |
| `.mat` MATLAB outputs (masked cubes, ROI spectra, reference spectra, cluster maps) | 978 | 7.57 GB |
| `.png` (RGB scene, viewfinder, ROI, cluster map) | 1,680 | 1.31 GB |
| `.csv` (per-pixel indices + per-image summaries) | 1,690 | 0.60 GB |
| `.hdr` ENVI headers | 960 | 2 MB |
| `.xml` Specim metadata + manifests | 480 | 1 MB |
| `.mlx` MATLAB live scripts | 3 | <1 MB |

## 2. Directory structure (as actually found)

```
Publish_Data/
├── Annual_Sowthistle_Data/
│   └── {standard, drought, overwater, highfert, lowfert}/
│       ├── {Jan6, Jan9, Jan15, Jan24, Feb5}/          # acquisition session
│       │   └── <capture_id>/                          # e.g. 026
│       │       ├── capture/   <id>.raw/.hdr, DARKREF_<id>.*, WHITEREF_<id>.*
│       │       ├── metadata/  <id>.xml                # timestamp, description, GPS
│       │       ├── results/   REFLECTANCE_<id>.dat/.hdr/.png,
│       │       │              RGBSCENE/RGBVIEWFINDER/RGBBACKGROUND_<id>.png,
│       │       │              REFLECTANCE_<id>_ROI.png,
│       │       │              REFLECTANCE_<id>_masked_cube.mat,
│       │       │              REFLECTANCE_<id>_roi_spectra.mat,
│       │       │              REFLECTANCE_<id>_reference_spectrum.mat,
│       │       │              REFLECTANCE_<id>_UnsupervisedResults.mat,
│       │       │              REFLECTANCE_<id>_ClusterMap.png
│       │       └── manifest.xml
│       └── summary_metrics/
│           ├── all_mean_metrics.csv                   # NDVI, RedEdge, PRI, ratio, entropy
│           ├── average_reflectance/REFLECTANCE_<id>_mean_spectrum.csv   # 204 values
│           ├── <SP>_<Treat>_MeanMetrics/meanMetrics_REFLECTANCE_<id>.csv
│           └── <SP>_<Treat>_{NDVI,PRI,RedEdge,Entropy,BandRatio}/*.csv  # per-pixel
├── Little_Mallow_Data/   … same, sessions {Jan24, Feb5, Mar4}
└── MATLAB_Scripts/{ROI_Script.mlx, Final_Metrics.mlx, Average_Reflectance.mlx}
```

**Inconsistency (cosmetic):** little mallow session folders are named
`Data_Jan24`/`Data_Feb5`/`Data_Mar4` for `drought` and `highfert` but
`Jan24`/`Feb5`/`Mar4` for the other three treatments. Normalised in
`plant_stress.data.loader._session_label`. One directory is also misspelled
(`As_Dought_BandRatio`).

## 3. Sensor and spectral axis

From the ENVI headers (identical across all 240 reflectance cubes):

- Sensor **Specim IQ**, serial 190-1100893, firmware 2019.05.31.1
- **204 bands, 397.32 – 1003.58 nm**, mean spacing ≈ 2.98 nm
  (the article says "400–1000 nm at approximately 7 nm intervals"; 7 nm is the
  optical **resolution/FWHM**, not the band spacing — both statements are
  consistent, but the sampling interval is ~3 nm)
- 512 × 512 pixels, BIL interleave, ENVI data type 4 (float32) for reflectance,
  type 12 (uint16) for raw
- Integration time 2 ms, 150 fps, GPS ≈ 36.6496 N, −121.7916 W (CSU Monterey Bay)
- Calibration: white-reference tile per session; dark-current and bad-pixel
  correction applied internally by the camera firmware (per the article's
  supplementary information)

## 4. Composition — verified counts

| Species | Treatments | Sessions | Images/treatment | Total |
|---|---|---|---|---|
| Annual sowthistle (*Sonchus oleraceus*) | 5 | 5 (Jan 6, Jan 9, Jan 15, Jan 24, Feb 5 2025) | 30 | **150** |
| Little mallow (*Malva parviflora*) | 5 | 3 (Jan 24, Feb 5, Mar 3 2025) | 18 | **90** |
| | | | | **240** |

Perfectly balanced: 6 images per species × treatment × session, i.e. the six
biological replicates. **Class balance is exact**, so accuracy and balanced
accuracy coincide in-domain; balanced accuracy is still used because the two
species contribute unequally in transfer settings.

Both species were imaged on **2025-01-24 and 2025-02-05** — two sessions are
shared, which matters when interpreting cross-species results (part of the
target data comes from the same days as part of the source data).

`data/processed/metadata.csv` has one row per acquisition with: `sample_id, species,
treatment, session, session_index, capture_id, acquisition_date,
capture_timestamp_date, clock_anomaly, description_*, within_session_rank,
putative_plant_id, spectrum_file, metrics_file, published_*` and recomputed
indices.

## 5. Integrity findings

### 5.1 No duplicated cubes ✅
All 240 `.dat` reflectance cubes are **byte-distinct** (240 distinct CRC32/size
pairs, 0 duplicate groups). Checked because capture IDs repeat across folders
(next item).

### 5.2 Capture-ID collisions are benign ✅
31 `(species, session, capture_id)` keys appear under **two different treatment
folders** — e.g. sowthistle Jan 15 capture `059` exists under both `overwater`
and `standard`. All 31 pairs have **different timestamps** and **different
camera description codes matching their own folder** (`059`: `asow` at 12:16:42
vs `sas` at 12:19:45). The Specim IQ capture counter simply restarts for each
treatment recording block. Folder + capture ID jointly identify an acquisition;
capture ID alone does not. *(`outputs/tables/data_audit/audit_capture_id_collisions.csv`)*

### 5.3 Camera clock fault — 26 acquisitions (10.8%) ⚠️
26 sowthistle captures carry a timestamp that is a **day/month transposition**
of their folder date, identically in the XML sidecar and the ENVI header:

| Folder | Recorded as | Affected |
|---|---|---|
| `Jan6` | 2024-06-01 (`01-06-2024`) | 13 |
| `Jan9` | 2025-09-01 (`01-09-2025`) | 13 |

Left uncorrected this fragments two sessions into spurious extra groups and
places captures in 2024 and in the future. **Mitigation:** session membership is
taken from the folder, the session's calendar date is the modal instrument
timestamp within it, within-session ordering uses the monotonic capture counter
rather than the clock, and every affected row is flagged `clock_anomaly=True`.

### 5.4 Contradictory treatment labels — 12 acquisitions (5%) ⚠️
The camera `description` field decodes for 237/240 acquisitions. Species agrees
with the folder in **237/237**; treatment agrees in **225/237**. The 12
disagreements:

| Acquisition | Folder says | Description says |
|---|---|---|
| AS · lowfert · Jan9 · 044–049 (6) | no fertilizer | `SAS` = standard |
| AS · highfert · Jan9 · 050–054 (5) | excess fertilizer | `SAS` = standard |
| AS · lowfert · Jan15 · 067 (1) | no fertilizer | `SAS` = standard |

The eleven Jan 9 cases are **consecutive captures immediately following the
standard block** (038–043, also `SAS`), so the most economical explanation is a
description field that was not updated between treatment blocks rather than 11
misfiled images. The folder hierarchy is the label the authors documented, and
is used throughout. The label-sensitivity reruns (`scripts/03_run_shift_protocols.py --stage run --rep all --label-sensitivity`) repeat the headline
protocols with these 12 removed so the ambiguity cannot silently drive a
conclusion. *(3 descriptions remain undecodable: one empty, one `drought` with
no species token, one contradictory `nfstd`.)*

### 5.5 Data quality ✅
No missing or corrupt samples: all 240 acquisitions have a published mean
spectrum, no NaNs, and reflectance within [0.024, 0.891]. Our recomputed indices
agree with the published ones (Pearson r): NDVI **0.991**, red-edge NDVI
**0.985**, band ratio **0.958**, PRI **0.912** — confirming the band↔wavelength
mapping is correct. The residual differences are expected and structural: the
published values are the **mean of per-pixel index values**, ours are indices
computed **from the mean spectrum**; for nonlinear ratios these differ by
Jensen's inequality. The two are kept as separate columns and never interchanged.

### 5.6 One corrupt detector band and two degenerate blue-edge bands ⚠️
Adjacent VNIR bands of a vegetation spectrum are almost perfectly correlated
across acquisitions (r > 0.99 throughout). Three bands are not:

| Band | λ (nm) | Neighbour r | Roughness | Mean reflectance | Verdict |
|---:|---:|---:|---:|---:|---|
| 203 | 1003.58 | **0.179** | – | **0.248** vs ~0.583 next door | invalid/truncated detector column |
| 0 | 397.32 | 0.996 | **0.0268** (≈150× median) | 0.076 | sensor low-sensitivity blue edge |
| 1 | 400.20 | 0.996 | **0.0128** | 0.062 | sensor low-sensitivity blue edge |

This is not cosmetic. **SNV divides each spectrum by its standard deviation
across bands**, so one wild band perturbs *every* normalised value: removing band
203 changes the SNV-normalised matrix by a mean absolute 0.129 (max 0.600). Band
203 had also ranked **first** in a preliminary cross-species importance ranking —
an artifact masquerading as the most transferable wavelength.

**Mitigation.** `plant_stress.data.loader.band_quality` flags bands by neighbour correlation
(< 0.90) and spectral roughness (> 60× the median), removing exactly these
three and retaining **201 bands spanning 403.09–1000.49 nm**. The roughness
threshold is deliberately loose because the NIR plateau beyond ~930 nm is
genuinely noisier while remaining valid (neighbour r > 0.99 there); a tight
global threshold discarded 27 bands including the entire 932–1000 nm region,
which is where the real cross-species signal lives. Every threshold from 47× to
75× yields the identical three-band result, so the choice is robust rather than
tuned. All 32 bands in 900–1000 nm are retained.
*(`outputs/tables/data_audit/audit_band_quality.csv`)*

## 6. Can biological replicate identity be reconstructed? **No.**

This is the central methodological question, because the dataset's own
supplementary information states:

> "Since each plant was imaged repeatedly across multiple acquisition sessions,
> images of the same biological replicate are not independent... The correct
> partitioning unit for this dataset is the biological replicate, not the
> individual image... a leave-one-replicate-out cross-validation scheme is a
> natural and rigorous choice."

Searched exhaustively, and **no plant identifier exists** in: file names
(sequential camera counters only), the folder hierarchy (species/treatment/date
only), ENVI headers, Specim `metadata/*.xml` (`description` encodes species +
treatment only — `DLM`, `LMNF`, `SLM`, …), `manifest.xml`, the MATLAB outputs,
the `summary_metrics` tables, or the three MATLAB scripts. GPS varies by metres
between captures (handheld) and does not index pots.

**Recovery attempt and its result.** Within-session imaging order (rank 1–6
inside each species × treatment × session block) is the only candidate proxy.
We tested it rather than assuming it: if rank tracked a persistent individual,
same-rank spectra from *different* sessions should be more similar than
differently-ranked ones. Permutation test (2,000 permutations of rank labels
within sessions, SNV-normalised spectra, computed on the full published
204-band matrix before the band-quality mask of §5.6 is applied):

- statistic (mean distance difference − same) = **0.0163**
- null 0.000 ± 0.011 → **p = 0.070**

**There is no significant evidence that imaging order encodes plant identity**
(a weak, non-significant tendency in the expected direction, ~1.5 null SD).
Accordingly `putative_plant_id` is used **only** as a clearly-labelled
sensitivity analysis and never as the primary protocol.
*(`outputs/tables/data_audit/audit_plant_identity_test.json`)*

**Consequence.** Within-species results retain repeated-measures optimism of
unknown magnitude and are reported with that caveat. The primary experiment —
zero-shot cross-species transfer — is structurally immune, because sowthistle
and mallow plants are disjoint individuals by construction.

## 7. Discrepancy between the article and the archive

**Treatment definitions contradict each other inside the source article.**
Table 2 specifies:

| Condition | Fertilizer (N,P,K ppm) | Watering |
|---|---|---|
| Standard | 150, 20, 80 | 237 mL twice weekly |
| Drought | **300, 40, 160** | 118.5 mL twice weekly |
| Overwater | **75, 10, 40** | 474 mL twice weekly |
| Excess fertilizer | 300, 40, 160 | 237 mL twice weekly |
| No fertilizer | none | 237 mL twice weekly |

But the running text of the same section states "The drought group received
118.5 mL of water twice weekly and **nutrient equal to that of the standard**"
and "The overwatered group... received **nutrient equal to that of the
standard**."

These cannot both be true. **If Table 2 is correct, the treatments are not
single-factor:** "drought" would be confounded with excess fertiliser (identical
NPK to the `highfert` group), and "overwatering" confounded with reduced
fertiliser. That would make a 5-way "stress type" label a water × nutrient
composite, and it would specifically predict confusion between drought and
excess fertilizer. This is unresolved in the published record; it is recorded in
`docs/METHODOLOGY.md` (limitations) as a limitation and must qualify any physiological
interpretation of class-specific results. *Resolving it requires clarification from the
dataset's corresponding author (contact details are in the data paper).*

Other, minor deviations:
- The article reports "approximately 7 nm intervals"; the actual band **spacing**
  is ~2.98 nm (7 nm is the optical resolution).
- The `Data_Mar4` folder contains captures acquired **2025-03-03**.
- The article's Table 1 totals row reads "48" per condition, which is the
  30 + 18 sum across species; the per-species counts (30 and 18) are correct.

## 8. Available representations, and what we use

| Representation | Available | Used |
|---|---|---|
| Raw ENVI cubes (`.dat`, 512×512×204) | 240, 51 GB | **No** — not required for image-level modelling |
| Camera raw + white/dark refs (`.raw`) | 720, 26 GB | No |
| Masked cubes / ROI pixel spectra (`.mat`) | 480, 7.5 GB | No (available for pixel-level extensions) |
| **ROI mean spectrum (204 bands, CSV)** | **240** | **Yes — the primary feature matrix** |
| Per-image mean NDVI/RedEdge/PRI/ratio | 240 | Yes (comparison + validation) |
| Per-treatment table incl. spectral entropy | 10 | Yes |
| Per-pixel index values (NDVI/PRI/entropy/…) | 1,200 | No (pixel-level pseudo-replication) |
| ROI masks / cluster maps (PNG) | — | No |

The ROI mean spectrum is exactly what the authors' `Average_Reflectance.mlx`
computes, so we inherit their ROI definition (k-means cluster selection with
manual correction on ~8% of images by a single operator) rather than inventing
our own segmentation.

## 9. Summary of audit flags

| Finding | Severity | Handling |
|---|---|---|
| No biological replicate IDs despite documentation requiring them | **High** | Session-grouped primary protocol; tested putative proxy; cross-species headline is immune |
| Article Table 2 vs text contradiction on treatment definitions | **High** | Documented; qualifies class-level interpretation; author query recommended |
| Corrupt band 1003.58 nm + 2 degenerate blue-edge bands | **High** | Band-quality mask → 201 bands; contaminated SNV and topped a preliminary importance ranking |
| Camera clock fault, 26 acquisitions | Medium | Folder-authoritative sessions; rows flagged |
| Contradictory description labels, 12 acquisitions | Medium | Folder labels used; dedicated sensitivity analysis |
| Two acquisition sessions shared between species | Medium | Noted when interpreting transfer |
| Capture-ID collisions across treatment folders | Low | Resolved — distinct captures, counter reuse |
| Folder naming inconsistencies / typo | Low | Normalised in the loader |
| ~3 nm spacing vs "7 nm" in the article | Low | Clarified (resolution vs sampling) |
| Ambient greenhouse illumination, no irradiance logs | Medium | Acknowledged; drives session batch effects |

*Note on §8:* the table records the V1 choice. In the final study the 240 masked cubes
(`.mat`) **were** fetched and used for distributional, spatial, texture and learned
representations (§10); raw ENVI cubes and camera raw files were never needed.

---

## 10. Masked-cube audit and consolidated integrity findings (final study)

### 10.1 Selective acquisition of the masked cubes

* Only the 240 archive members ending `_masked_cube.mat` were fetched from the 43.2 GB ZIP
  with HTTP range requests against the cached central directory: **4.69 GB uncompressed,
  4.38 GB compressed** (`python scripts/01_prepare_data.py --stage cubes`).
* 2 worker threads (Zenodo returned HTTP 429 at higher concurrency); Retry-After /
  exponential backoff; every member CRC32- and size-verified in memory, written to `.part`
  and atomically renamed; restarts re-verify existing files. Zenodo was unavailable
  (HTTP 504) for part of the fetch; it resumed without re-downloading verified files.
* **Result: 240 / 240 verified, 0 failures** (`outputs/tables/data_audit/masked_cube_manifest.csv`).

### 10.2 File format (inspected on 9 files, then asserted on all 240)

| Property | Finding |
|---|---|
| Container | MATLAB 5.0 MAT-file (not v7.3/HDF5); readable with `scipy.io.loadmat` |
| Variables | exactly one: `maskedCube` |
| Shape / dtype | **512 × 512 × 204, float64** (all 240) |
| Mask | implicit: **NaN outside the ROI** in every band; **0** partially-NaN pixels |
| Mask provenance | authors' `ROI_Script.mlx`: k-means (10 clusters), manual cluster selection, `bwareaopen`, manual freehand erasing — the ROI is partly **manual** |

### 10.3 Cube vs published mean spectra

The ROI mean recomputed from every cube was compared with the published mean spectrum
(201 QC bands): correlation 1.000 for all 240; maximum absolute difference ≤ 6×10⁻¹⁶ for
239 acquisitions; one acquisition (`annual_sowthistle|lowfert|Feb5|113`) differs by up to
0.0022 reflectance (r = 1.000). The cubes are therefore exactly the data behind the published
means, and representation comparisons change only the *summary* of identical pixels
(`outputs/tables/data_audit/cube_integrity.csv`).

### 10.4 ROI statistics

ROI pixels per acquisition: median 28,662 (range 513–72,132); bounding box median ≈ 325 × 339 px;
reflectance inside ROIs up to 2.38 (0.8 % of values > 1 on average, specular; retained).
Median ROI pixels by species × session:

| | Jan 6 | Jan 9 | Jan 15 | Jan 24 | Feb 5 | Mar 3/4 |
|---|---:|---:|---:|---:|---:|---:|
| Sowthistle | 32,543 | 31,832 | 34,754 | 37,986 | 44,874 | – |
| Mallow | – | – | – | **2,840** | 20,776 | 22,391 |

Mallow on 2025-01-24 has ~7× fewer ROI pixels than later mallow dates (seedlings and/or camera
distance): morphology strongly encodes session for mallow, distribution/texture statistics on that
date rest on few pixels, and learned models sample small ROIs with replacement. The handheld sensor
means pixel-unit size conflates plant size with camera distance.

### 10.5 Consolidated integrity findings and how the final analysis handles them

Nothing here is evidence against the dataset authors; it is what an evaluation of this dataset must
account for.

| # | Finding | Scale | Handling | Effect on conclusions |
|---|---|---|---|---|
| 1 | Corrupt / degenerate edge bands (397.32, 400.20, 1003.58 nm) | 3 of 204 bands | removed before every representation (cubes included); `outputs/tables/data_audit/band_reference.csv` | none after removal (1003.58 nm otherwise ranked as the "most transferable" band) |
| 2 | Camera-clock day/month transpositions | 26 acquisitions (Jan 6, Jan 9) | session from folder; date = modal session timestamp | none (sessions intact) |
| 3 | Camera description contradicts folder label | 12 acquisitions (11 consecutive AS captures 2025-01-09, 1 on 01-15) | folder labels primary; headline representations re-run without the 12 | 5-way conclusions unchanged; **sowthistle binary S1 0.675 → 0.493** |
| 4 | Missing true plant identity | all 240 | session-level protocols; imaging-order proxy only for S0p and the permutation null; external potato dataset with true IDs | plant-level leakage across sessions **cannot be ruled out** |
| 5 | Session imbalance | 5 AS vs 3 LM sessions | explicit in validity criterion; S2m size control | directions not symmetric in temporal diversity |
| 6 | Article Table 2 vs prose on treatment definitions | treatment semantics | no class merging; physiology framed without attributing drought effects to water alone | class-level / physiological interpretation restricted |
| 7 | Cube-derived ROI mean ≠ published mean | 1 acquisition, max 0.0022 | recorded | none |
| 8 | Small mallow ROIs on 2025-01-24 | median 2,840 px vs ≈21k later | recorded; bags/patches sampled with replacement | morphology encodes session |
| 9 | Manual ROI editing | all cubes | morphology interpreted as ROI shape | spatial descriptors partly annotator-dependent |
| 10 | Potato duplicate signatures | plants 14, 15, 19 at DAI 10 | averaged per plant–session (`data/external/potato/README.md`) | none material |

Label-sensitivity results for all headline representations: `outputs/tables/sensitivity_results.csv`.
