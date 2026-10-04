#!/usr/bin/env python3
"""Stage 05 - compact learned spectral-spatial models (PCA-patch CNN, attention MIL).

Stages
------
train      Train/predict S1, S3 and S5 splits for each model x seed x task. Acquisitions
           are indivisible (patch/pixel leakage guard asserted in every run); PCA is fitted
           on training acquisitions only; early stopping on a validation session carved
           from training acquisitions. Resumable: runs already in runs_deep.csv are skipped
           (use --fresh to start over).
           -> outputs/tables/deep/{predictions_deep,runs_deep}.csv
           REQUIRES data/interim/roi_pixels/ (from the downloaded cubes). CPU; about 1 h
           (3,287 s of training recorded for 168 runs = 2 models x 3 seeds x 2 tasks x 14 splits).
summarise  Seed-level and aggregated balanced accuracy with bootstrap CIs and paired
           deltas against the ROI mean classical baseline on identical rows.
           -> outputs/tables/deep/learned_models_{seed_level,summary}.csv  (about 4 minutes)

Example
-------
  python scripts/05_run_deep_models.py --stage summarise
"""

from __future__ import annotations

import argparse
import os


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=["train", "summarise", "all"])
    ap.add_argument("--models", default="mil,cnn")
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--tasks", default="five_way,binary")
    ap.add_argument("--epochs", type=int, default=60)
    ap.add_argument("--patience", type=int, default=15)
    ap.add_argument("--fresh", action="store_true", help="train: delete existing deep predictions/runs first")
    args = ap.parse_args()
    if args.stage in ("train", "all"):
        from plant_stress.evaluation import deep_run
        from plant_stress.utils.common import TABLES_DEEP
        if args.fresh:
            for f in ("predictions_deep.csv", "runs_deep.csv"):
                p = os.path.join(TABLES_DEEP, f)
                if os.path.exists(p):
                    os.remove(p)
        deep_run.run(models=args.models, seeds=args.seeds, tasks=args.tasks, epochs=args.epochs, patience=args.patience)
    if args.stage in ("summarise", "all"):
        from plant_stress.evaluation import deep_summary
        deep_summary.summarise()


if __name__ == "__main__":
    main()
