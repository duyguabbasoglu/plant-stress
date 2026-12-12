#!/usr/bin/env python3
"""Stage 09 - extension E3: spectra vs transcriptome vs metabolome across independent lettuce growouts.

Dataset: Kandpal et al. (2026) Plant Phenomics 8(3):100223, doi:10.1016/j.plaphe.2026.100223
(CC BY 4.0); Supplementary Data via Europe PMC PMC13308413. Notes: data/external/lettuce_kandpal2026/README.md.
Analysis plan (frozen before any model was fitted): docs/preregistration/lettuce_multiomics.md.

Stages
------
fetch      Download the supplement package (~25 MB, MD5-checked), keep mmc1/mmc2/mmc4.
           -> data/external/lettuce_kandpal2026/data/ (git-ignored). Network.
run        L-R / L-W / L-E for spectra, metabolome, RNA (DAT 5+14) and the DAT 0 spectral negative
           control, with nested selection. -> outputs/tables/lettuce/  ~10 min.
summarise  Metrics, bootstrap CIs, paired contrasts, confusion matrices (from saved predictions).
posthoc    POST-HOC bank-by-treatment tables (not pre-specified).
"""

from __future__ import annotations

import argparse

STAGES = ["fetch", "run", "summarise", "posthoc"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    args = ap.parse_args()
    for stage in (STAGES if args.stage == "all" else [args.stage]):
        if stage == "fetch":
            from plant_stress.data.lettuce import fetch_lettuce
            print(fetch_lettuce())
        elif stage == "run":
            from plant_stress.evaluation.lettuce import run
            run()
        elif stage == "summarise":
            from plant_stress.evaluation.lettuce import summarise
            summarise()
        elif stage == "posthoc":
            from plant_stress.evaluation.lettuce import posthoc_bank_confound
            print(posthoc_bank_confound().round(2).to_string(index=False))


if __name__ == "__main__":
    main()
