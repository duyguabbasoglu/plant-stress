"""Random-access reader for a remote ZIP archive over HTTP range requests.

Motivation
----------
The target dataset (Zenodo 10.5281/zenodo.17398082) is published as a single
43.2 GB ZIP file. Downloading and extracting it locally would require ~86 GB of
free disk. Zenodo's file endpoint honours HTTP ``Range`` requests (verified:
returns 206 for a byte range at a non-zero offset), so we can expose the remote
object as a seekable file-like object and hand it to :mod:`zipfile`. This lets
us (a) list the archive contents, and (b) extract only the small processed
files (.mat, masks, scripts, metadata) while skipping the multi-GB raw cubes.

Usage
-----
>>> rf = HTTPRangeFile(URL)
>>> import zipfile; zf = zipfile.ZipFile(rf)
>>> zf.namelist()[:5]
"""

from __future__ import annotations

import io
import os
import time

import requests

from plant_stress.utils.common import CONFIG

ZENODO_ZIP_URL = CONFIG["primary_dataset"]["url"]

# Read granularity. ZIP central directories and .mat files are read in many
# small chunks by zipfile/h5py; a block cache with a generous block size keeps
# the number of HTTP round-trips manageable.
DEFAULT_BLOCK = 1 << 20  # 1 MiB
MAX_CACHE_BLOCKS = 512  # ~512 MiB ceiling on the in-memory cache


class HTTPRangeFile(io.RawIOBase):
    """A seekable, read-only file-like view of a remote HTTP resource.

    Implements block-aligned caching so that the many small reads issued by
    :mod:`zipfile` (and by HDF5 when reading a v7.3 ``.mat``) collapse into a
    modest number of range requests.
    """

    def __init__(
        self,
        url: str,
        block_size: int = DEFAULT_BLOCK,
        session: requests.Session | None = None,
        retries: int = 5,
    ) -> None:
        self.url = url
        self.block_size = block_size
        self.retries = retries
        self.session = session or requests.Session()
        self._pos = 0
        self._cache: dict[int, bytes] = {}
        self._cache_order: list[int] = []
        self.bytes_fetched = 0
        self.n_requests = 0
        self._size = self._head_size()

    # ---- size -----------------------------------------------------------
    def _head_size(self) -> int:
        for attempt in range(self.retries):
            try:
                r = self.session.head(self.url, allow_redirects=True, timeout=60)
                if "content-length" in r.headers and r.status_code < 400:
                    return int(r.headers["content-length"])
                # Fall back to a 1-byte range request, which reports
                # Content-Range: bytes 0-0/<total>.
                r = self.session.get(
                    self.url,
                    headers={"Range": "bytes=0-0"},
                    allow_redirects=True,
                    timeout=60,
                )
                cr = r.headers.get("content-range", "")
                if "/" in cr:
                    return int(cr.rsplit("/", 1)[1])
            except requests.RequestException:
                time.sleep(2 * (attempt + 1))
        raise OSError("could not determine remote file size")

    @property
    def size(self) -> int:
        return self._size

    # ---- io.RawIOBase protocol ------------------------------------------
    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def writable(self) -> bool:
        return False

    def tell(self) -> int:
        return self._pos

    def seek(self, offset: int, whence: int = os.SEEK_SET) -> int:
        if whence == os.SEEK_SET:
            self._pos = offset
        elif whence == os.SEEK_CUR:
            self._pos += offset
        elif whence == os.SEEK_END:
            self._pos = self._size + offset
        else:  # pragma: no cover
            raise ValueError(f"bad whence {whence}")
        self._pos = max(0, min(self._pos, self._size))
        return self._pos

    # ---- range fetching -------------------------------------------------
    def _fetch(self, start: int, end_inclusive: int) -> bytes:
        end_inclusive = min(end_inclusive, self._size - 1)
        if end_inclusive < start:
            return b""
        headers = {"Range": f"bytes={start}-{end_inclusive}"}
        last_err: Exception | None = None
        for attempt in range(self.retries):
            try:
                r = self.session.get(
                    self.url, headers=headers, allow_redirects=True, timeout=300
                )
                if r.status_code not in (200, 206):
                    raise OSError(f"HTTP {r.status_code} for range {headers['Range']}")
                data = r.content
                if r.status_code == 200 and len(data) == self._size:
                    # Server ignored the range; slice locally (should not happen
                    # for Zenodo, but keep the reader correct if it does).
                    data = data[start : end_inclusive + 1]
                self.n_requests += 1
                self.bytes_fetched += len(data)
                return data
            except (requests.RequestException, OSError) as exc:
                last_err = exc
                time.sleep(2 * (attempt + 1))
        raise OSError(f"range fetch failed: {last_err}")

    def _block(self, idx: int) -> bytes:
        blk = self._cache.get(idx)
        if blk is not None:
            return blk
        start = idx * self.block_size
        blk = self._fetch(start, start + self.block_size - 1)
        self._cache[idx] = blk
        self._cache_order.append(idx)
        while len(self._cache_order) > MAX_CACHE_BLOCKS:
            self._cache.pop(self._cache_order.pop(0), None)
        return blk

    def read(self, n: int = -1) -> bytes:  # type: ignore[override]
        if n is None or n < 0:
            n = self._size - self._pos
        n = min(n, self._size - self._pos)
        if n <= 0:
            return b""
        # Large sequential reads bypass the block cache: one request, no
        # memory retained. This is the path used when streaming out a member.
        if n >= 4 * self.block_size:
            data = self._fetch(self._pos, self._pos + n - 1)
            self._pos += len(data)
            return data
        out = bytearray()
        pos = self._pos
        remaining = n
        while remaining > 0:
            idx = pos // self.block_size
            off = pos - idx * self.block_size
            blk = self._block(idx)
            if not blk:
                break
            take = blk[off : off + remaining]
            if not take:
                break
            out += take
            pos += len(take)
            remaining -= len(take)
        self._pos = pos
        return bytes(out)

    def readinto(self, b) -> int:  # type: ignore[override]
        data = self.read(len(b))
        b[: len(data)] = data
        return len(data)

    def stats(self) -> dict:
        return {
            "requests": self.n_requests,
            "mb_fetched": round(self.bytes_fetched / 1e6, 2),
        }


def open_remote_zip(url: str = ZENODO_ZIP_URL, block_size: int = DEFAULT_BLOCK):
    """Return ``(zipfile.ZipFile, HTTPRangeFile)`` for the remote archive."""
    import zipfile

    rf = HTTPRangeFile(url, block_size=block_size)
    zf = zipfile.ZipFile(rf)
    return zf, rf
