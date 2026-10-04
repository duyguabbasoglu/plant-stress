# outputs/

Every result the analyses produced. All of it is committed — these are measurements about the
data, not copies of it, so unlike `data/processed/` they can be published. The findings can be
read without running anything. Regenerate the files at the top level of `tables/` and everything
in `figures/` from the saved per-analysis tables with:

```bash
python scripts/07_make_outputs.py --stage all
```

That stage fits no models — it only reads tables — so a figure can never disagree with the
number behind it.

## `tables/`

The CSVs directly inside `tables/` are the assembled, human-readable results. Subfolders hold
the per-analysis detail they were assembled from.

| File | Content | Produced by |
|---|---|---|
| `key_numbers.csv` | every headline number with its source table and row filter | `scripts/07 --stage key-numbers` |
| `dataset_summary.csv` | composition of both datasets | `scripts/07 --stage tables` |
| `protocols.csv` | definition of every protocol (S0–S5, P0–P4f) | `scripts/07 --stage tables` |
| `baseline_results.csv` | within-species random / plant-grouped / session-holdout results | `scripts/07 --stage tables` |
| `forward_temporal_results.csv` | forward temporal extrapolation (S4) | `scripts/07 --stage tables` |
| `shift_results.csv`, `shift_paired_contrasts.csv` | the shift ladder on identical target rows, and its paired deltas | `scripts/07 --stage tables` |
| `representation_results.csv`, `representation_paired_contrasts.csv` | the 15 representations vs the ROI mean baseline | `scripts/07 --stage tables` |
| `species_identity_results.csv` | how strongly each representation encodes species | `scripts/07 --stage tables` |
| `deep_model_results.csv` | learned spectral–spatial models, mean ± SD over seeds | `scripts/07 --stage tables` |
| `external_validation.csv`, `external_validation_paired_contrasts.csv` | potato P0–P4f and the inflation contrasts | `scripts/07 --stage tables` |
| `source_validity.csv` | permutation test of source temporal validity | `scripts/07 --stage tables` |
| `sensitivity_results.csv` | re-runs without the 12 disputed labels | `scripts/07 --stage tables` |
| `spectral_variance_partition.csv` | session vs treatment vs species variance shares | `scripts/07 --stage tables` |
| `per_session_errors.csv` | per-session balanced accuracy, macro-F1 and prediction collapse | `scripts/07 --stage errors` |

| Subfolder | Content | Produced by |
|---|---|---|
| `data_audit/` | composition, band quality, label cross-check, capture-ID collisions, plant-identity permutation test, cube manifest | `scripts/01` |
| `eda/` | index summaries, embedding statistics, NIR treatment differences | `scripts/02 --stage eda` |
| `variance_partition/` | variance decomposition, including per-wavelength shares | `scripts/02 --stage variance` |
| `probe/` | pre-registered 970 nm water-band probe: values, trajectories, effects, stability | `scripts/02 --stage probe` |
| `shift/` | per-representation predictions, selections, metrics, ladders, paired contrasts, permutation nulls | `scripts/03` |
| `representations/` | representation ablation, paired deltas vs the ROI mean, species-identity diagnostic | `scripts/04` |
| `deep/` | learned-model predictions, run records, seed-level and aggregated summaries | `scripts/05` |
| `potato/` | external-validation metadata, audit, predictions, selections, metrics, paired contrasts, sanity checks | `scripts/06` |
| `error_analysis/` | per-session and per-class error breakdowns | `scripts/07 --stage errors` |

`shift/` keeps one file per representation and per analysis, so a filename says what it holds:
`predictions_*`, `selection_*`, `exploratory_*` (candidate configurations, never headline),
`shift_metrics_*`, `shift_ladder_*`, `shift_paired_*`, `source_validity_*`, `perm_null_*`.

## `figures/`

`fig1`–`fig7` are the main figures; `supplement/` holds `figS1`–`figS7`. Each is written as
both PNG (300 dpi) and PDF.

| Figure | Shows |
|---|---|
| `fig1_design_taxonomy` | the protocol taxonomy: what each split holds out |
| `fig2_shift_ladder` | the shift ladder evaluated on identical target rows |
| `fig3_random_vs_identity_vs_session` | what random, identity-aware and session-held-out splits each report |
| `fig4_representation_comparison` | the 15 representations against the ROI mean baseline |
| `fig5_same_date_vs_unseen_date` | cross-species transfer with and without the target's date in the source |
| `fig6_learned_vs_classical` | learned spectral–spatial models against the classical baseline |
| `fig7_spectral_variance_partition` | how much spectral variance session, treatment and species each explain |
| `supplement/figS1`–`figS7` | confusion matrices, permutation nulls, water probe, per-session errors, EDA |

## Not committed

`outputs/logs/` (run records) and model checkpoints are git-ignored. They are provenance for a
particular machine, not results; everything needed to re-derive a number is in `tables/`.
