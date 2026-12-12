#!/usr/bin/env python3
"""Stage 06 - external validation on the longitudinal potato HSI dataset (true plant IDs).

Dataset: Lapajne et al. (2024), doi:10.5281/zenodo.14267877 (CC-BY-4.0). See
data/external/potato/README.md for structure, integrity findings and label mapping.

Stages
------
fetch      Download data.zip (877 kB), verify MD5, extract to data/external/potato/.  Network.
run        Protocols P0, P0w, P1 (true-plant-grouped), P2 (held-out session), P3 (forward),
           P4 (unseen plant + session), P4f for VNIR and VNIR+SWIR, water deficit and 10-way
           labels, nested model selection with inner splits of the same grouping type.
           -> outputs/tables/potato/{potato_predictions,potato_selection,potato_metadata,potato_audit}.*
           About 5 minutes on a laptop. Then runs `summarise`.
summarise  Metrics with plant-cluster bootstrap CIs and paired inflation contrasts.
           -> outputs/tables/potato/{potato_metrics,potato_paired}.csv
sanity     Fixed-model (no selection) session-holdout checks and per-session effect directions.
           -> outputs/tables/potato/potato_sanity_{effects,models}.csv  (seconds)
physiology Extension E1: same-session gas exchange / fluorescence as label-validity check,
           alternative target and threshold diagnostic (H1-H5, plan frozen in
           docs/preregistration/potato_physiology.md) plus one post-hoc direction analysis.
           -> outputs/tables/potato_physiology/*.csv  (about 4 minutes)
           Not part of `all`, which keeps reproducing the original results unchanged.
physiology-audit   post-hoc E1 sensitivity analyses A1-A6 -> outputs/tables/potato_physiology/audit_*.csv
physiology-figure  -> outputs/figures/extension/figE1_potato_physiology.{png,pdf} (reads tables only)

Does not need the primary-dataset cubes.

Example
-------
  python scripts/06_run_external_validation.py --stage all
"""

from __future__ import annotations

import argparse

STAGES = ["fetch", "run", "summarise", "sanity", "physiology", "physiology-audit", "physiology-figure"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    args = ap.parse_args()
    stages = ["fetch", "run", "sanity"] if args.stage == "all" else [args.stage]  # run includes summarise
    for stage in stages:
        if stage == "fetch":
            from plant_stress.data.potato import fetch_potato
            print("potato data at", fetch_potato())
        elif stage == "run":
            from plant_stress.evaluation import potato
            potato.run()
        elif stage == "summarise":
            from plant_stress.evaluation import potato
            potato.summarise()
        elif stage == "sanity":
            from plant_stress.analysis import potato_sanity
            potato_sanity.run()
        elif stage == "physiology":
            from plant_stress.evaluation import potato_physiology
            potato_physiology.run()
            print(potato_physiology.posthoc_direction_stability().round(3).to_string(index=False))
        elif stage == "physiology-audit":
            from plant_stress.evaluation import potato_physiology
            potato_physiology.run_audit()
        elif stage == "physiology-figure":
            from plant_stress.reporting.extension_figures import fig_e1_potato_physiology
            print(fig_e1_potato_physiology())


if __name__ == "__main__":
    main()
