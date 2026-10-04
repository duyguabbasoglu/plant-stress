#!/usr/bin/env python3
"""Stage 03 - shift protocols S0-S5 with nested, source-only model selection (primary dataset).

Stages
------
run          Fit/select/predict every split of S0, S0p, S1, S2, S2m, S3, S4, S5 for a
             representation (15 candidate configurations selected by leave-one-session-out
             on training rows only).
             -> outputs/tables/shift/{predictions,selection,exploratory}_<rep>.csv
             ~10-90 s per representation. Non-mean representations need
             data/processed/features/ (tracked; built from cubes by scripts/01 --stage features).
summarise    Metrics with bootstrap CIs, shift ladder on identical rows, paired contrasts,
             superseded bootstrap validity table, target-selected (exploratory) best.
             -> outputs/tables/shift/{shift_metrics,shift_ladder,shift_paired,source_validity,exploratory_best}_<rep>.csv
             Several minutes per representation (all 21 prediction sets: ~22 min in 7 parallel processes).
permutation  Source temporal-validity permutation test: the whole nested S1 pipeline re-run
             under labels permuted among putative plants.
             -> outputs/tables/shift/{source_validity_perm,perm_null}_<rep>.csv
             Long: hours for 500 permutations on the ROI mean.

--rep all runs every representation (run: 15 representations; summarise: every saved
predictions file; permutation: the 7 representations and permutation counts used in the study).
--label-sensitivity runs/summarises the reruns without the 12 disputed labels.

Examples
--------
  python scripts/03_run_shift_protocols.py --stage run --rep mean_spectrum
  python scripts/03_run_shift_protocols.py --stage run --rep all --label-sensitivity
  python scripts/03_run_shift_protocols.py --stage summarise --rep all
  python scripts/03_run_shift_protocols.py --stage permutation --rep mean_spectrum --n-perm 500
"""

from __future__ import annotations

import argparse
import glob
import os


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=["run", "summarise", "permutation"])
    ap.add_argument("--rep", default="mean_spectrum", help="representation name, or 'all'")
    ap.add_argument("--protocols", default="S0,S0p,S1,S2,S2m,S3,S4,S5", help="run: comma-separated protocol subset")
    ap.add_argument("--tasks", default="five_way,binary", help="run: comma-separated tasks")
    ap.add_argument("--families", default="", help="run: restrict candidate model families (comma list)")
    ap.add_argument("--exclude-disputed", action="store_true", help="run: drop the 12 acquisitions with contradictory labels")
    ap.add_argument("--label-sensitivity", action="store_true", help="run: execute the predefined label-sensitivity reruns")
    ap.add_argument("--n-perm", type=int, default=None, help="permutation: number of permutations (default: study setting)")
    args = ap.parse_args()

    from plant_stress.features.representations import LABEL_SENSITIVITY_RUNS, PERMUTATION_RUNS, REPRESENTATIONS
    from plant_stress.utils.common import TABLES_SHIFT

    if args.stage == "run":
        from plant_stress.evaluation import shift_run
        if args.label_sensitivity:
            reps = LABEL_SENSITIVITY_RUNS if args.rep == "all" else {args.rep: LABEL_SENSITIVITY_RUNS[args.rep]}
            for rep, protocols in reps.items():
                shift_run.run(rep=rep, protocols=protocols, tasks=args.tasks, exclude_disputed=True, families=args.families)
        else:
            for rep in REPRESENTATIONS if args.rep == "all" else [args.rep]:
                shift_run.run(rep=rep, protocols=args.protocols, tasks=args.tasks,
                              exclude_disputed=args.exclude_disputed, families=args.families)
    elif args.stage == "summarise":
        from plant_stress.evaluation import shift_summary
        if args.rep == "all":
            tags = sorted(os.path.basename(p)[len("predictions_"):-4] for p in glob.glob(os.path.join(TABLES_SHIFT, "predictions_*.csv")))
        else:
            tags = [args.rep]
        for tag in tags:
            shift_summary.summarise(tag)
    else:
        from plant_stress.evaluation import validity
        runs = PERMUTATION_RUNS if args.rep == "all" else {args.rep: PERMUTATION_RUNS.get(args.rep, 200)}
        for rep, n in runs.items():
            validity.run(rep=rep, n_perm=args.n_perm or n)


if __name__ == "__main__":
    main()
