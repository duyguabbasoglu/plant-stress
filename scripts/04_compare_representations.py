#!/usr/bin/env python3
"""Stage 04 - representation comparison on identical test rows (primary dataset).

For S1, S2, S3 and S5, every representation with saved shift predictions is compared with
the ROI mean-spectrum baseline by a paired bootstrap on the same test acquisitions, and a
species-identity diagnostic (leave-one-shared-date-out species classification) is computed.

Inputs   outputs/tables/shift/{predictions,shift_metrics}_<rep>.csv (scripts/03),
         data/processed/features/*.npz (tracked)
Outputs  outputs/tables/representations/{representation_ablation,
         representation_paired_vs_mean,species_identity_diagnostic}.csv
Runtime  about 10 minutes (paired bootstraps for 224 comparisons). Does not need the downloaded cubes.

Example
-------
  python scripts/04_compare_representations.py
"""

from __future__ import annotations

import argparse


def main() -> None:
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    from plant_stress.evaluation import representations
    representations.run()


if __name__ == "__main__":
    main()
