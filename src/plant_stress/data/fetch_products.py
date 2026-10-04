"""Fetch the small processed files we need from the 43 GB Zenodo archive.

The published archive is a single 43.2 GB ZIP whose bulk (51 GB uncompressed) is
ENVI reflectance cubes. Zenodo honours HTTP range requests, so this script reads
the ZIP central directory remotely and extracts only the ~2.5 MB of processed
products, sidecar metadata and ENVI headers required for image-level modelling.

Files fetched per acquisition (240 acquisitions):
  summary_metrics/average_reflectance/REFLECTANCE_<id>_mean_spectrum.csv  (204-band ROI mean)
  summary_metrics/<SP>_<TR>_MeanMetrics/meanMetrics_REFLECTANCE_<id>.csv  (NDVI/RedEdge/PRI/ratio)
  <capture>/metadata/<id>.xml                                            (timestamp, description)
  <capture>/results/REFLECTANCE_<id>.hdr                                 (wavelengths, geometry)
  <capture>/results/REFLECTANCE_<id>_reference_spectrum.mat              (independent mean spectrum)
  <capture>/manifest.xml
plus the 10 per-treatment summary_metrics/all_mean_metrics.csv tables.

Integrity: every extracted member is verified against the CRC32 recorded in the
archive's central directory, so a file written here is byte-identical to the
published one.

Run with ``python scripts/01_prepare_data.py --stage products``.
"""

from __future__ import annotations

import collections
import os

from plant_stress.data.zenodo import fetch_members, read_central_directory
from plant_stress.utils.common import RAW_PRODUCTS, TABLES_AUDIT, get_logger, save_json


def wanted(name: str) -> bool:
    base = os.path.basename(name)
    return (
        ("/average_reflectance/" in name and name.endswith(".csv"))
        or base.startswith("meanMetrics_")
        or base == "all_mean_metrics.csv"
        or ("/metadata/" in name and name.endswith(".xml"))
        or base == "manifest.xml"
        or ("/results/REFLECTANCE_" in name and name.endswith(".hdr"))
        or name.endswith("_reference_spectrum.mat")
    )


def run(workers: int = 4, refresh_listing: bool = False) -> None:
    LOG = get_logger("fetch", "01_prepare_data_products.log")
    members = read_central_directory(refresh=refresh_listing)
    LOG.info("archive contains %d entries", len(members))

    sel = [m for m in members if not m.is_dir and wanted(m.name)]
    LOG.info(
        "selecting %d files (%.2f MB) out of %.1f GB of archive content",
        len(sel),
        sum(m.file_size for m in sel) / 1e6,
        sum(m.file_size for m in members) / 1e9,
    )
    fetch_members(sel, RAW_PRODUCTS, workers=workers, progress_every=100)
    LOG.info("harvest complete -> %s", RAW_PRODUCTS)

    # Archive-level integrity audit: are any reflectance cubes byte-identical?
    by = collections.defaultdict(list)
    for m in members:
        if m.name.endswith(".dat"):
            by[(m.crc, m.file_size)].append(m.name)
    dups = {f"{k[0]:08x}_{k[1]}": v for k, v in by.items() if len(v) > 1}
    save_json(
        {
            "n_dat_files": sum(len(v) for v in by.values()),
            "n_distinct_contents": len(by),
            "n_duplicate_groups": len(dups),
            "duplicate_groups": dups,
        },
        os.path.join(TABLES_AUDIT, "archive_duplicate_audit.json"),
    )
    LOG.info(
        "duplicate audit: %d .dat files, %d distinct contents, %d duplicate groups",
        sum(len(v) for v in by.values()),
        len(by),
        len(dups),
    )
