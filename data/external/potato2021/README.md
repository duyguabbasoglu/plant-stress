# Potato-CV dataset (Zenodo 10.5281/zenodo.7936850) — observation audit

The directory name `potato2021` is historical; the images were acquired 2022-05-11 to 2022-06-08 (timestamps in the file names), which agrees with the article (April–August 2022); the Zenodo description's "2021" is an error in the record. See `docs/extension/NAMING_AND_PROVENANCE.md`.

Zenodo 10.5281/zenodo.7936850 (v0.1, CC BY 4.0, concept DOI 10.5281/zenodo.7936849); article
Lapajne et al. 2024, *Plants* 13(14):1918, doi:10.3390/plants13141918. The archive itself is
not redistributed; this folder holds only listings derived from its ZIP central directories
(`central_directories.json`, 5 MB of range requests) and the manifests built from them.
Rebuild: `python scripts/08_potato2021.py --stage manifest`.

## Counts

| Source | Plants | Notes |
|---|---|---|
| Zenodo description / article §2.1 | 46 planted (KK 28, KS 18; half of each cultivar to drought: 14/14, 9/9) | exclusions or deaths not stated |
| Archive, any session | 51 labels (KK-K 15, KK-S 15, KS-K 10, KS-S 11) | |
| Archive, all 5 sessions | 47 labels (KK-K 15, KK-S 14, KS-K 9, KS-S 9) | |
| Labels missing from later sessions | KK-S-01, KS-K-15, KS-S-04 (sessions 1–2 only); KS-S-12 (1–3) | |

Tiles per session: 1,823 / 2,185 / 2,526 / 1,801 / 1,383 (total 9,718). Per cultivar × treatment:
KK-K 3,217, KK-S 2,772, KS-K 1,742, KS-S 1,987 — identical to article §2.4, which confirms the
treatment code (K = control, S = drought; also stated in the Zenodo description) and that the
article used exactly these tiles, including those of the four early-only labels.

## Interpretation and decisions

* **Object indexing.** `A_B_C__L1_L2_L3__imaging-X__ID`: B is a 1-based index into L. With 0-based
  indexing, labels would map to 34/34/31/31/31 plants per session and only 6 would recur in all
  sessions; with 1-based indexing every (session, raw image, object) carries one label and every
  label is one object per session.
* **47 vs 46.** Removing the four early-only labels reproduces the article's KS numbers exactly
  (9 + 9) but leaves KK with 29 rather than 28. Which KK plant is extra cannot be determined;
  all 47 are kept. It is possible that the four early-only labels are plants removed during the
  experiment (e.g. destructive sampling or failure), but the record does not say so.
* **Persistent identity.** Supported (constant labels, cultivar-treatment-index structure, one
  object per label per session) but not stated explicitly by the authors.
* **Biological vs technical replication.** Plants are biological replicates; tiles (2–97 per
  plant-session, median ≈ 40) are technical sub-samples of one plant at one time and are never
  treated as independent.
* **Plants per raw image.** Each raw image shows up to three plants of mixed cultivar/treatment,
  so treatment is not confounded with raw image within a session.
* **Physiology.** No physiology file in the record. Leaf water potential (article Tables A1/A2;
  8 + 8 plants per cultivar, absolute MPa) uses labels that do not match the image labels
  (KS-S-06/07/08 do not exist in the image archive; both blocks of Table A2 are labelled KS-S;
  KK-S-01 has values in sessions 3–5 but no images). Not joinable per plant; used only as
  aggregate evidence that the deficit was expressed in all five sessions (p ≤ 0.029).
