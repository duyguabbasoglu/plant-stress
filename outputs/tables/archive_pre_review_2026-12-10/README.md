# Archive: tables as they stood before the independent review (2026-12-10)

These are copies of the derived tables before the uncertainty corrections. They are kept for
transparency and are **not** current results.

- **What changed.** Bootstrap resampling now keeps each biological unit (plant or pot) whole
  across sessions/domains whenever the unit is not nested within the stratum. Previously, the
  same plant could be drawn independently in each session stratum.
- **Not affected.** Point estimates, and analyses whose units are nested within their strata
  (maize pots within genotype, lettuce plants within growout).
- **Maize contrast p-values.** These were bootstrap tail proportions; they are replaced by a
  paired pot-level prediction-swap test (protocol predictions swapped within pots; not a
  treatment-randomisation test).
- **Change log.** `docs/extension/REVIEW_CORRECTIONS_2026-12-10.md`.
