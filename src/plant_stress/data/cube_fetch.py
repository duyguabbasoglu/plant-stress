"""Selective, resumable, CRC-verified fetch of the 240 masked cubes.

Only members ending ``_masked_cube.mat`` are fetched (≈4.38 GB compressed of
the 43.2 GB archive). Design:

* low concurrency (default ``--workers 2``) because Zenodo throttles bursts
  with HTTP 429 (handled with Retry-After / exponential backoff in
  ``plant_stress.data.zenodo._ranged_get``);
* every member is CRC32-verified in memory before being written, then written
  to ``<path>.part`` and atomically renamed, so an interrupted run never leaves
  a truncated file under the final name;
* on restart, a file whose size matches the central directory is re-hashed and
  skipped only if its CRC also matches (``--trust-size`` skips the re-hash);
* an integrity manifest (path, size, CRC, species, treatment, session, capture
  ID, sample_id) is written after every completed file.

Usage::

    python scripts/01_prepare_data.py --stage cubes --limit 5 --smallest   # inspection
    python scripts/01_prepare_data.py --stage cubes --workers 2             # everything
"""

from __future__ import annotations

import os
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from types import SimpleNamespace

import pandas as pd
import requests

from plant_stress.data.zenodo import ZENODO_ZIP_URL, _fetch_member, read_central_directory
from plant_stress.utils.common import CUBES, ROOT, TABLES_AUDIT

DEST = CUBES
MANIFEST = os.path.join(TABLES_AUDIT, "masked_cube_manifest.csv")
SPECIES_DIR = {"Annual_Sowthistle_Data": "annual_sowthistle", "Little_Mallow_Data": "little_mallow"}


def parse_member(name: str) -> dict:
    # Publish_Data/<Species>/<treatment>/<session folder>/<capture>/results/REFLECTANCE_<id>_masked_cube.mat
    parts = name.split("/")
    species = SPECIES_DIR[parts[1]]
    treatment, session = parts[2], parts[3].replace("Data_", "")
    capture = parts[4]
    return {
        "species": species, "treatment": treatment, "session": session, "capture_id": capture,
        "sample_id": f"{species}|{treatment}|{session}|{capture}",
    }


def local_path(m) -> str:
    return os.path.join(DEST, m.name)


def file_crc(path: str) -> int:
    crc = 0
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            crc = zlib.crc32(chunk, crc)
    return crc & 0xFFFFFFFF


def run(workers: int = 2, limit: int = 0, smallest: bool = False, trust_size: bool = False) -> None:
    args = SimpleNamespace(workers=workers, limit=limit, smallest=smallest, trust_size=trust_size)

    members = [m for m in read_central_directory() if m.name.endswith("_masked_cube.mat")]
    assert len(members) == 240, f"expected 240 masked cubes, found {len(members)}"
    if args.limit:
        members = sorted(members, key=lambda m: m.file_size)[: args.limit] if args.smallest else members[: args.limit]

    rows, todo = {}, []
    for m in members:
        p = local_path(m)
        rec = {**parse_member(m.name), "archive_path": m.name, "local_path": os.path.relpath(p, ROOT),
               "file_size": m.file_size, "compress_size": m.compress_size, "crc32": f"{m.crc:08x}"}
        if os.path.exists(p) and os.path.getsize(p) == m.file_size and (
            args.trust_size or file_crc(p) == m.crc
        ):
            rows[m.name] = {**rec, "verified": True}
        else:
            todo.append((m, p, rec))
    print(f"{len(rows)} already valid, {len(todo)} to fetch "
          f"({sum(m.compress_size for m, _, _ in todo) / 1e9:.2f} GB compressed)", flush=True)

    def write_manifest():
        os.makedirs(os.path.dirname(MANIFEST), exist_ok=True)
        pd.DataFrame(sorted(rows.values(), key=lambda r: r["sample_id"])).to_csv(MANIFEST, index=False)

    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=args.workers * 2))
    t0, done, nbytes, failures = time.time(), 0, 0, []

    def job(m, p):
        data = _fetch_member(session, ZENODO_ZIP_URL, m, retries=6)  # size + CRC verified inside
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p + ".part", "wb") as fh:
            fh.write(data)
        os.replace(p + ".part", p)
        return len(data)

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(job, m, p): (m, rec) for m, p, rec in todo}
        for fut in as_completed(futs):
            m, rec = futs[fut]
            try:
                nbytes += fut.result()
                rows[m.name] = {**rec, "verified": True}
            except Exception as exc:  # noqa: BLE001 - record and continue; rerun resumes
                failures.append((m.name, str(exc)))
                print(f"  FAILED {m.name}: {exc}", flush=True)
            done += 1
            write_manifest()
            if done % 10 == 0 or done == len(todo):
                el = time.time() - t0
                print(f"  {done}/{len(todo)}  {nbytes / 1e9:.2f} GB  {nbytes / 1e6 / max(el, 1):.1f} MB/s", flush=True)
    write_manifest()
    print(f"verified on disk: {len(rows)}; failures: {len(failures)}")
    if failures:
        sys.exit(1)
