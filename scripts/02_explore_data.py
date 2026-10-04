#!/usr/bin/env python3
"""Stage 02 - exploratory and descriptive analyses (no classifiers).

Stages
------
eda       Design overview, mean / difference spectra, within-treatment dispersion, PCA and
          UMAP embeddings with silhouettes (species / treatment / session), index summaries,
          NIR (760-1000 nm) treatment-minus-control differences per species and session.
          -> outputs/figures/supplement/figS5-S7_*, outputs/tables/eda/
          About 1 minute.
variance  Spectral variance partition: session vs treatment vs species (weeds) and
          session vs water vs true plant identity (potato; split-plot), with restricted
          permutation tests, plus per-wavelength shares.
          -> outputs/tables/variance_partition/
          Uses potato raw data if present (scripts/06 --stage fetch). About 15 seconds.
probe     Pre-registered 970 nm water-band probe (docs/preregistration/water_probe.md):
          trajectories, per-session Hedges g, stability.
          -> outputs/tables/probe/
          Uses data/processed/features/probe_wbi_ndwi.npz if present. Seconds.

No stage requires the downloaded cubes.

Example
-------
  python scripts/02_explore_data.py --stage all
"""

from __future__ import annotations

import argparse

STAGES = ["eda", "variance", "probe"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    ap.add_argument("--n-perm", type=int, default=999, help="variance: permutations per test")
    args = ap.parse_args()
    for stage in STAGES if args.stage == "all" else [args.stage]:
        if stage == "eda":
            from plant_stress.analysis import eda
            eda.run()
        elif stage == "variance":
            from plant_stress.analysis import variance_partition
            variance_partition.run(n_perm=args.n_perm)
        elif stage == "probe":
            from plant_stress.analysis import water_probe
            water_probe.run()


if __name__ == "__main__":
    main()
