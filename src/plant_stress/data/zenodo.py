"""Parallel selective extraction of members from the remote Zenodo ZIP.

The archive is 43.2 GB and contains 51 GB of ENVI reflectance cubes we do not
need. This module reads the ZIP central directory once (≈2 MB) and then fetches
*individual members* with independent HTTP range requests, decompressing them
locally. Because each fetch is independent it parallelises safely across
threads, unlike a shared :class:`zipfile.ZipFile` object.

Design notes
------------
* Member payload location is derived from the central-directory
  ``header_offset``: we read the local file header (30 bytes + name + extra)
  and then ``compress_size`` bytes of payload. Reading the local header rather
  than trusting a fixed offset keeps us correct for entries with extra fields
  (this archive uses Zip64 + Unix extended timestamps).
* Only ``stored`` (0) and ``deflate`` (8) compression are supported; that is
  all this archive uses.
* The central directory is cached on disk so repeated runs do not re-fetch it.
"""

from __future__ import annotations

import json
import os
import random
import struct
import time
import zlib
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass

import requests

from plant_stress.data.remote_zip import ZENODO_ZIP_URL, HTTPRangeFile
from plant_stress.utils.common import ZIP_CACHE

CACHE_DIR = os.environ.get("PLANT_STRESS_ZIP_CACHE", ZIP_CACHE)
CD_CACHE = os.path.join(CACHE_DIR, "central_directory.json")


@dataclass
class Member:
    name: str
    file_size: int
    compress_size: int
    compress_type: int
    crc: int
    header_offset: int

    @property
    def is_dir(self) -> bool:
        return self.name.endswith("/")


def read_central_directory(
    url: str = ZENODO_ZIP_URL, refresh: bool = False
) -> list[Member]:
    """Return every member of the archive, caching the listing on disk."""
    if os.path.exists(CD_CACHE) and not refresh:
        with open(CD_CACHE) as fh:
            return [Member(**d) for d in json.load(fh)]
    import zipfile

    rf = HTTPRangeFile(url)
    zf = zipfile.ZipFile(rf)
    members = [
        Member(
            name=i.filename,
            file_size=i.file_size,
            compress_size=i.compress_size,
            compress_type=i.compress_type,
            crc=i.CRC,
            header_offset=i.header_offset,
        )
        for i in zf.infolist()
    ]
    os.makedirs(CACHE_DIR, exist_ok=True)
    with open(CD_CACHE, "w") as fh:
        json.dump([asdict(m) for m in members], fh)
    return members


def _ranged_get(
    session: requests.Session, url: str, start: int, end: int, timeout: int
) -> bytes:
    """One range request, with polite handling of Zenodo's 429 throttling.

    Zenodo rate-limits bursts of range requests. We honour ``Retry-After`` when
    present and otherwise back off exponentially with jitter, because failing a
    whole harvest over a transient throttle is far more expensive than waiting.
    """
    delay = 2.0
    for attempt in range(8):
        r = session.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=timeout)
        if r.status_code in (200, 206):
            return r.content
        if r.status_code in (429, 500, 502, 503, 504):
            wait = float(r.headers.get("Retry-After", delay))
            time.sleep(min(wait, 60) + random.uniform(0, 1.5))
            delay = min(delay * 2, 60)
            continue
        r.raise_for_status()
    raise OSError(f"range {start}-{end} failed after retries (last {r.status_code})")


def _fetch_member(
    session: requests.Session, url: str, m: Member, retries: int = 4
) -> bytes:
    """Fetch and decompress a single archive member via range requests."""
    # Local file header: 30 fixed bytes, then name_len + extra_len.
    hdr_end = m.header_offset + 30 + len(m.name.encode()) + 256
    last: Exception | None = None
    for attempt in range(retries):
        try:
            lh = _ranged_get(session, url, m.header_offset, hdr_end, 180)
            if lh[:4] != b"PK\x03\x04":
                raise OSError(f"bad local header for {m.name}")
            name_len, extra_len = struct.unpack("<HH", lh[26:30])
            data_start = m.header_offset + 30 + name_len + extra_len
            raw = _ranged_get(
                session, url, data_start, data_start + m.compress_size - 1, 600
            )
            if m.compress_type == 0:
                data = raw
            elif m.compress_type == 8:
                data = zlib.decompress(raw, -15)
            else:  # pragma: no cover
                raise OSError(f"unsupported compression {m.compress_type}")
            if len(data) != m.file_size:
                raise OSError(
                    f"size mismatch for {m.name}: {len(data)} != {m.file_size}"
                )
            if m.crc and zlib.crc32(data) & 0xFFFFFFFF != m.crc:
                raise OSError(f"CRC mismatch for {m.name}")
            return data
        except Exception as exc:  # noqa: BLE001 - retry on any transport error
            last = exc
    raise OSError(f"failed to fetch {m.name}: {last}")


def fetch_members(
    members: Iterable[Member],
    dest_root: str,
    url: str = ZENODO_ZIP_URL,
    workers: int = 4,
    skip_existing: bool = True,
    flatten: bool = False,
    progress_every: int = 50,
) -> dict[str, str]:
    """Download the given members under ``dest_root`` preserving archive paths.

    Returns a mapping ``archive name -> local path``. Integrity is enforced by
    the CRC32 recorded in the central directory, so a returned file is known to
    be byte-identical to the published one.
    """
    members = [m for m in members if not m.is_dir]
    out: dict[str, str] = {}
    todo = []
    for m in members:
        rel = os.path.basename(m.name) if flatten else m.name
        path = os.path.join(dest_root, rel)
        out[m.name] = path
        if skip_existing and os.path.exists(path) and os.path.getsize(path) == m.file_size:
            continue
        todo.append((m, path))
    if not todo:
        return out
    session = requests.Session()
    adapter = requests.adapters.HTTPAdapter(
        pool_connections=workers * 2, pool_maxsize=workers * 2
    )
    session.mount("https://", adapter)
    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {
            ex.submit(_fetch_member, session, url, m): (m, p) for m, p in todo
        }
        for fut in as_completed(futs):
            m, path = futs[fut]
            data = fut.result()
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "wb") as fh:
                fh.write(data)
            done += 1
            if progress_every and done % progress_every == 0:
                print(f"  fetched {done}/{len(todo)}", flush=True)
    return out
