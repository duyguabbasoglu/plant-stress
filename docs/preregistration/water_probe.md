# Pre-registration — 970 nm water-band physiology probe (Phase 7)

Written **before** any probe feature was computed or evaluated on either species
(sprint date 2026-09-13). Nothing in this file was changed after results existed;
any later deviation is recorded in the "Deviations" section at the bottom.

## Band verification (after the canonical 201-band QC mask)

| Target | Nearest retained band | Index in 201-band set | Index in published 204 |
|---:|---:|---:|---:|
| 860 nm | 859.42 nm | 154 | 156 |
| 900 nm | 899.06 nm | 167 | 169 |
| 970 nm | 969.63 nm | 190 | 192 |

The masked bands (397.32, 400.20, 1003.58 nm) are not involved.

## Primary probe

**WBI = R900 / R970** (water band index, Peñuelas et al. 1993 formulation),
computed as R(899.06) / R(969.63).

* acquisition-level on the published ROI mean spectrum (`wbi_meanspec`), and
* as a per-pixel map over valid plant pixels in the masked cube (distribution
  summaries; used in Phases 3/4 once cubes are available).

## One sensitivity variant

**NDWI970 = (R860 − R970) / (R860 + R970)** — computed as
(R(859.42) − R(969.63)) / (R(859.42) + R(969.63)). Chosen because a normalised
difference of the *same* 900/970 pair is a monotone transform of WBI and would
test nothing new. No other ratios, bands or window searches will be run.

## Pre-specified analyses

1. **Trajectories:** mean ± SE of WBI by species × treatment × session.
2. **Stability statistic:** for each species and session, the standardised
   treatment effect of drought vs standard (Hedges' g) and the one-way ANOVA
   η² of treatment. Stability = consistency of sign and magnitude across
   sessions, and across species on the two shared dates (2025-01-24, 2025-02-05).
3. **Classification probe:** the 1–2 probe features fed to the same shift
   protocols (S1, S2, S3, S5) and the same source-only selection as every other
   representation, tasks 5-way and binary. Compared against the full-spectrum
   mean representation on identical test rows (paired bootstrap).
4. **Question asked:** does a low-dimensional physiologically motivated feature
   degrade *less* (S1 → S2 → S3 → S5) than a full-spectrum classifier? It is
   *not* asked whether it is more accurate, and no water mechanism is claimed.

## Caveat declared in advance

The source article's Table 2 and prose disagree on whether the drought group
also received additional fertiliser (docs/DATASET_AUDIT.md §7), so a "drought"
effect on WBI cannot be attributed purely to water status.

## Deviations

(none yet)

*Editorial note: one output path was updated when the repository was reorganised. No
pre-specified content was changed.*
