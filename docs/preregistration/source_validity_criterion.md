# Source temporal-validity criterion (Phase 10)

An **evaluation principle**, not a theorem.

> A cross-species (or, generally, cross-domain) result is interpreted as
> evidence about *species* transfer only if the source model has first
> demonstrated above-chance generalisation under the relevant within-species
> temporal holdout (S1, nested, source-only selection). Otherwise failure or
> success in the target cannot be attributed to species shift, because the
> source model has not been shown to carry a temporally stable stress signal
> in the first place.

## Operationalisation (fixed before the permutation results were computed)

For source species *s*, task *t*, representation *r*:

**V1 — nested session-holdout permutation test (primary).**
Treatment labels are permuted among *putative plants* of species *s* (each
putative plant keeps one permuted label across all its sessions, preserving the
repeated-measures structure and exact class balance per session). The *entire*
nested S1 pipeline (inner LOSO selection over 15 configurations, refit,
held-out-session prediction) is re-run for each permutation. p = (1 + #{null ≥
observed}) / (1 + N), N = 500 for mean_spectrum (reduced for costlier
representations if needed; N recorded in the table).
V1 passes if p < 0.05.

**V2 — per-session consistency (secondary).** The held-out-session balanced
accuracy exceeds chance in *every* held-out session.

**Verdict.**
* V1 and V2 pass → *source temporally valid*: transfer results are
  interpretable as species-transfer evidence (still subject to target-date and
  sample-size limits).
* V1 passes, V2 fails → *weakly valid*: interpret with explicit caveat.
* V1 fails → *not established*: the cross-species result is reported but marked
  "not interpretable as isolated species generalization".

## Deviation note (transparent record)

A first implementation used bootstrap CIs of the pooled S1 estimate. After
running it on mean_spectrum we found that neither available bootstrap is
adequate for this purpose: resampling acquisitions within sessions ignores that
sessions themselves are random (anti-conservative), while a cluster bootstrap
over 3 mallow sessions has only 10 distinct resamples (degenerate). Those CIs
had already been seen (they placed mallow 5-way S1 = 0.300 above chance). The
criterion was therefore changed to the permutation test above, which re-runs the
whole nested pipeline and respects the repeated-measures structure. Both the
bootstrap-based verdicts (`source_validity_<rep>.csv`) and the permutation-based
verdicts (`source_validity_perm_<rep>.csv`) are retained. The putative-plant proxy is
used only to define a structure-preserving null; it is not claimed to be true
plant identity.

*Editorial note: the permutation table name above was corrected to the actual file pattern
(`outputs/tables/shift/source_validity_perm_<rep>.csv`, combined in
`outputs/tables/source_validity.csv`) when the repository was reorganised. No pre-specified
content was changed.*
