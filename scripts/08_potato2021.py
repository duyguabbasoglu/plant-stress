#!/usr/bin/env python3
"""Stage 08 - extension E2: independent-experiment replication on Potato-CV (code name potato2021).

Dataset: Zenodo 10.5281/zenodo.7936850 (CC BY 4.0); article doi:10.3390/plants13141918.
Audit and inclusion decisions: data/external/potato2021/README.md.
Analysis plan (frozen before download): docs/preregistration/potato2021_replication.md.

Stages
------
manifest   Range-read the five ZIP central directories (~5 MB), decode tile labels, select
           4 tiles per plant-session.  -> data/external/potato2021/data/*.csv   Network.
fetch      Range-fetch the 969 selected tiles (~5.9 GB compressed, never stored), keep per-tile
           plant-pixel statistics.  -> data/external/potato2021/data/tiles/*.npz   Network, ~1-2 h,
           resumable.
run        Protocols Q0-Q4, Q1c/Q2c, C1 with nested selection (VNIR primary; VNIR+SWIR; k=2 tiles
           and all-51-plant sensitivity variants).  -> outputs/tables/potato2021/   ~15-25 min.
summarise  Metrics, plant-cluster CIs, paired contrasts, confusion matrices (from saved predictions).
variance   Descriptive session / group / plant variance partition.
tiers      Deployment-matched tiers (Amendment A1): sparse testing and control-referenced
           normalisation, 2021 (pre-specified) and 2024 (exploratory). -> outputs/tables/deployment_tiers/
figure     -> outputs/figures/extension/figE2_potato2021_replication.{png,pdf} (reads tables only).
"""

from __future__ import annotations

import argparse

STAGES = ["manifest", "fetch", "run", "summarise", "variance", "tiers", "figure"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    args = ap.parse_args()
    for stage in (STAGES if args.stage == "all" else [args.stage]):
        if stage == "manifest":
            from plant_stress.data.potato2021 import write_manifests
            write_manifests()
        elif stage == "fetch":
            from plant_stress.data.potato2021 import fetch_selected
            fetch_selected()
        elif stage == "run":
            from plant_stress.evaluation import potato2021
            potato2021.run()
        elif stage == "summarise":
            from plant_stress.evaluation import potato2021
            potato2021.summarise()
        elif stage == "variance":
            from plant_stress.evaluation import potato2021
            print(potato2021.variance_partition().round(4).to_string(index=False))
        elif stage == "tiers":
            from plant_stress.evaluation import deployment_tiers as dt
            print(dt.run_potato2024().round(3).to_string(index=False))
            print(dt.run_potato2021(4).round(3).to_string(index=False))
            print(dt.run_potato2021(2).round(3).to_string(index=False))
        elif stage == "figure":
            from plant_stress.reporting.extension_figures import fig_e2_replication
            print(fig_e2_replication())


if __name__ == "__main__":
    main()
