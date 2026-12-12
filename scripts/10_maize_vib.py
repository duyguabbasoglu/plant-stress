#!/usr/bin/env python3
"""Stage 10 - extension E4: independent-laboratory test in maize (VIB-UGent PHENOVISION).

Dataset: Zenodo 10.5281/zenodo.7807989 (CC BY 4.0), processed_data.7z (12.9 MB);
article doi:10.1186/s13007-023-01102-1 (CC BY 4.0). Notes: data/external/maize_vib2023/README.md.
Analysis plan (frozen before any spectrum was modelled): docs/preregistration/maize_vib_independent_lab.md.

Stages
------
fetch      Download processed_data.7z (MD5-checked) and extract the VNIR tables (needs py7zr or 7z).
run        M-R, M-P, M-W, M-WP, M-G (day >= 5; day >= 10 sensitivity), M-0 (day 0), M-X (TF -> DR).
           -> outputs/tables/maize_vib/   ~10-20 min, CPU.
summarise  Metrics, pot-cluster CIs, paired contrasts, Holm (from saved predictions).
"""

from __future__ import annotations

import argparse

STAGES = ["fetch", "run", "summarise"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    args = ap.parse_args()
    for stage in (STAGES if args.stage == "all" else [args.stage]):
        if stage == "fetch":
            from plant_stress.data.maize_vib import fetch_maize
            print(fetch_maize())
        elif stage == "run":
            from plant_stress.evaluation.maize_vib import run
            run()
        elif stage == "summarise":
            from plant_stress.evaluation.maize_vib import summarise
            summarise()


if __name__ == "__main__":
    main()
