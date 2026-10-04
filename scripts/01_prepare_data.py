#!/usr/bin/env python3
"""Stage 01 - acquire and prepare the primary (annual sowthistle / little mallow) dataset.

Stages
------
products  Range-fetch ~2.5 MB of processed products (ROI mean spectra, Specim metadata
          sidecars, ENVI headers, published index tables) from the 43.2 GB Zenodo ZIP
          (doi:10.5281/zenodo.17398082) without downloading the archive; CRC32-verified.
          -> data/raw/zenodo_products/, outputs/tables/data_audit/archive_duplicate_audit.json
          Network. A few minutes.
metadata  Acquisition metadata, 204-band spectra, band-quality mask (201 bands kept) and the
          data-integrity audit (label cross-check, capture-ID collisions, camera-clock
          anomalies, plant-identity recoverability permutation test).
          -> data/processed/{metadata.csv,spectra.npy,wavelengths.npy,band_mask.npy}
          -> outputs/tables/data_audit/
          Needs data/raw/zenodo_products/. About 1 minute.
cubes     Fetch the 240 masked cubes (4.69 GB), resumable, CRC-verified.
          -> data/raw/masked_cubes/, outputs/tables/data_audit/masked_cube_manifest.csv
          Network. Roughly 1-2 h depending on Zenodo throttling.
extract   Compact loss-free ROI pixel records + cube-vs-published mean-spectrum check.
          -> data/interim/roi_pixels/, outputs/tables/data_audit/cube_integrity.csv
          REQUIRES the downloaded cubes. Tens of minutes.
features  Distribution, index, morphology, texture, fusion and water-probe features.
          -> data/processed/features/<representation>.npz
          REQUIRES data/interim/roi_pixels/. About 2 minutes.

All tracked outputs of this stage are already in the repository, so later stages can run
without repeating it.

Examples
--------
  python scripts/01_prepare_data.py --stage metadata
  python scripts/01_prepare_data.py --stage cubes --workers 2
"""

from __future__ import annotations

import argparse

STAGES = ["products", "metadata", "cubes", "extract", "features"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    ap.add_argument("--workers", type=int, default=None, help="parallel range requests (default: products 4, cubes 2)")
    ap.add_argument("--limit", type=int, default=0, help="cubes/extract: process at most N files (inspection)")
    ap.add_argument("--smallest", action="store_true", help="cubes: with --limit, take the smallest files")
    ap.add_argument("--trust-size", action="store_true", help="cubes: skip CRC re-hash of existing files")
    ap.add_argument("--refresh-listing", action="store_true", help="products: re-read the remote ZIP central directory")
    args = ap.parse_args()
    for stage in STAGES if args.stage == "all" else [args.stage]:
        if stage == "products":
            from plant_stress.data import fetch_products
            fetch_products.run(workers=args.workers or 4, refresh_listing=args.refresh_listing)
        elif stage == "metadata":
            from plant_stress.data import build_metadata
            build_metadata.run()
        elif stage == "cubes":
            from plant_stress.data import cube_fetch
            cube_fetch.run(workers=args.workers or 2, limit=args.limit, smallest=args.smallest, trust_size=args.trust_size)
        elif stage == "extract":
            from plant_stress.data import cube_extract
            cube_extract.run(limit=args.limit)
        elif stage == "features":
            from plant_stress.features import cube
            cube.build_features()


if __name__ == "__main__":
    main()
