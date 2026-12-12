"""2021 potato water-deficit HSI experiment (extension E2): manifest, selective tile fetch, loading.

Dataset: Lapajne J., Vončina A., Žibrat U. et al. Zenodo 10.5281/zenodo.7936850 (v0.1, CC BY 4.0);
article: Lapajne et al. (2024) Plants 13(14):1918, doi:10.3390/plants13141918.
Design audit and inclusion decisions: data/external/potato2021/README.md.
Analysis plan: docs/preregistration/potato2021_replication.md.

The archive is five ZIPs (60 GB) of 64 x 64 x 448 reflectance tiles (ENVI BIP float32, background
pixels 0). Nothing is downloaded in bulk: the ZIP central directories are read with HTTP range
requests, and only the selected tiles' compressed bytes are fetched, inflated in memory,
CRC-checked, reduced to per-tile statistics and discarded. Per-tile results are written one file
per tile, so an interrupted fetch resumes where it stopped.
"""

from __future__ import annotations

import json
import os
import re
import struct
import time
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests

from plant_stress.utils.common import DATA

ROOT2021 = DATA / "external" / "potato2021"
RAW2021 = ROOT2021 / "data"  # git-ignored
TILES = RAW2021 / "tiles"
URL = "https://zenodo.org/api/records/7936850/files/imaging-{k}.zip/content"
SESSIONS = (1, 2, 3, 4, 5)
N_BANDS, N_VNIR = 448, 160
K_TILES = 4
NAME = re.compile(r"^(\d+)_(\d+)_(\d+)__(.+?)__imaging-(\d)__(.+)\.img$")


# --------------------------------------------------------------------------
# manifest
# --------------------------------------------------------------------------
def fetch_central_directories() -> dict:
    """Read the five ZIP central directories by range request (~5 MB) and cache them."""
    import zipfile

    from plant_stress.data.remote_zip import HTTPRangeFile

    path = RAW2021 / "central_directories.json"
    if path.exists():
        return json.load(open(path))
    os.makedirs(RAW2021, exist_ok=True)
    out = {}
    for k in SESSIONS:
        zf = zipfile.ZipFile(HTTPRangeFile(URL.format(k=k)))
        out[str(k)] = [(i.filename, i.file_size, i.compress_size, i.header_offset, i.CRC, i.compress_type)
                       for i in zf.infolist()]
    with open(path, "w") as fh:
        json.dump(out, fh)
    return out


def build_manifest() -> pd.DataFrame:
    """One row per tile with its label decoded (object index B is 1-based)."""
    d = fetch_central_directories()
    rows = []
    for k, infos in d.items():
        for f, size, csize, off, crc, ctype in infos:
            base = f.split("/")[-1]
            if not base.endswith(".img"):
                continue
            m = NAME.match(base)
            if m is None:
                raise ValueError(f"unparsed tile name {base}")
            A, B, C, labs, X, ID = m.groups()
            L = labs.split("_")
            if not 1 <= int(B) <= len(L):
                raise ValueError(f"object index out of range: {base}")
            if int(X) != int(k):
                raise ValueError(f"session mismatch: {f}")
            lab = L[int(B) - 1]
            rows.append({"session": int(k), "member": f, "raw_image": int(A), "object": int(B), "slice": int(C),
                         "labels_on_image": labs, "label": lab, "cultivar": lab[:2], "treatment": lab[3],
                         "size": size, "csize": csize, "offset": off, "crc": crc, "ctype": ctype})
    T = pd.DataFrame(rows)
    assert (T.groupby(["session", "raw_image", "object"]).label.nunique() == 1).all()
    assert (T.groupby(["session", "label"])[["raw_image", "object"]].nunique().max(axis=1) == 1).all()
    assert set(T.treatment) == {"K", "S"} and set(T.cultivar) == {"KK", "KS"}
    T["water"] = T.treatment.map({"K": "control", "S": "drought"})
    n_sess = T.groupby("label").session.nunique()
    T["in_all_sessions"] = T.label.map(n_sess == len(SESSIONS))
    return T


def select_tiles(T: pd.DataFrame, k: int = K_TILES) -> pd.DataFrame:
    """Deterministic, value-blind sampling: per plant-session, k tiles at evenly spaced
    positions of the slice-index order (all tiles if fewer than k)."""
    out = []
    for (s, lab), g in T.groupby(["session", "label"], sort=True):
        g = g.sort_values("slice")
        if len(g) <= k:
            pick = np.arange(len(g))
        else:
            pick = np.unique(np.round(np.linspace(0, len(g) - 1, k)).astype(int))
        out.append(g.iloc[pick].assign(sample_rank=range(len(pick))))
    return pd.concat(out, ignore_index=True)


def write_manifests() -> pd.DataFrame:
    T = build_manifest()
    os.makedirs(RAW2021, exist_ok=True)
    T.to_csv(RAW2021 / "tile_manifest_all.csv", index=False)
    S = select_tiles(T)
    S.to_csv(RAW2021 / "tile_selection.csv", index=False)
    obs = (T.groupby(["label", "cultivar", "treatment", "water", "session", "in_all_sessions"])
           .size().rename("n_tiles_available").reset_index()
           .merge(S.groupby(["label", "session"]).size().rename("n_tiles_selected").reset_index(),
                  on=["label", "session"]))
    obs.to_csv(RAW2021 / "observation_manifest.csv", index=False)
    print(f"tiles {len(T)}, plant-sessions {len(obs)}, selected tiles {len(S)}, "
          f"compressed bytes to fetch {S.csize.sum() / 1e9:.2f} GB")
    return obs


# --------------------------------------------------------------------------
# fetch
# --------------------------------------------------------------------------
def _tile_path(r) -> str:
    return str(TILES / f"s{r.session}_a{r.raw_image}_b{r.object}_c{r.slice}.npz")


N_LINES = 8  # deviation D1: only the first 8 of 64 raster lines of each tile are read


def _range(session: requests.Session, url: str, a: int, b: int) -> bytes:
    with session.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=(30, 90), allow_redirects=True,
                     stream=True) as resp:
        if resp.status_code != 206:
            raise OSError(f"HTTP {resp.status_code}")
        return b"".join(resp.iter_content(1 << 18))


def _fetch_tile(r, session: requests.Session, retries: int = 6, n_lines: int = N_LINES) -> np.ndarray:
    """Range-fetch the beginning of one ZIP member and inflate only its first ``n_lines`` raster
    lines (BIP: each line = 64 pixels x 448 bands). Deviation D1 (throughput): the full member is
    not read, so its CRC32 cannot be checked; the inflated byte count is checked instead.
    With n_lines = 64 the whole member is read and the CRC32 is verified."""
    url = URL.format(k=r.session)
    need = n_lines * 64 * N_BANDS * 4
    last = None
    for attempt in range(retries):
        try:
            head = _range(session, url, int(r.offset), int(r.offset) + 29 + 1024)
            if head[:4] != b"PK\x03\x04":
                raise OSError("bad local header signature")
            n, e = struct.unpack("<HH", head[26:30])
            pos = int(r.offset) + 30 + n + e
            end = pos + int(r.csize)
            d = zlib.decompressobj(-15)
            out = b""
            chunk = int(r.csize * n_lines / 64 * 1.3) + 65536
            while len(out) < need and pos < end:
                b = _range(session, url, pos, min(end, pos + chunk) - 1)
                pos += len(b)
                out += d.decompress(b)
            if n_lines == 64:
                out += d.flush()
                if zlib.crc32(out) & 0xFFFFFFFF != int(r.crc) or len(out) != int(r.size):
                    raise OSError("CRC/size mismatch")
            if len(out) < need:
                raise OSError("short inflate")
            return np.frombuffer(out[:need], dtype="<f4").reshape(n_lines, 64, N_BANDS)
        except (requests.RequestException, OSError, zlib.error) as exc:
            last = exc
            time.sleep(3 * (attempt + 1))
    raise OSError(f"tile fetch failed for {r.member}: {last}")


def tile_stats(cube: np.ndarray) -> dict:
    """Per-tile summary over plant pixels.

    Background is encoded as NaN in every band (verified on a sample tile; the article says
    "set to zero"), so a plant pixel is one that is finite in all bands and not all-zero."""
    mask = np.isfinite(cube).all(axis=2) & np.any(cube != 0, axis=2)
    px = cube[mask].astype(np.float64)
    if len(px) == 0:
        return {"n_plant_px": 0, "mean": np.full(N_BANDS, np.nan), "std": np.full(N_BANDS, np.nan)}
    return {"n_plant_px": int(mask.sum()), "mean": px.mean(0), "std": px.std(0)}


def fetch_selected(n_workers: int = 3) -> None:
    S = pd.read_csv(RAW2021 / "tile_selection.csv")
    os.makedirs(TILES, exist_ok=True)
    # order only: the k=2 subset (sample_rank 0 and 2) of every plant-session first, so the
    # tile-sampling sensitivity analysis is possible before the full k=4 fetch completes
    S = S.assign(_first=~S.sample_rank.isin([0, 2])).sort_values(["_first", "session", "label", "sample_rank"])
    todo = [r for r in S.itertuples(index=False) if not os.path.exists(_tile_path(r))]
    print(f"{len(S) - len(todo)} tiles already done, {len(todo)} to fetch "
          f"({sum(int(r.csize) for r in todo) / 1e9:.2f} GB compressed)", flush=True)

    def work(r):
        sess = requests.Session()
        st = tile_stats(_fetch_tile(r, sess))
        tmp = _tile_path(r) + ".part.npz"
        np.savez(tmp, n_plant_px=st["n_plant_px"], mean=st["mean"], std=st["std"])
        os.replace(tmp, _tile_path(r))
        return r.member

    t0, done = time.time(), 0
    with ThreadPoolExecutor(n_workers) as ex:
        futs = [ex.submit(work, r) for r in todo]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 25 == 0 or done == len(todo):
                print(f"  {done}/{len(todo)} tiles, {time.time() - t0:.0f} s", flush=True)


# --------------------------------------------------------------------------
# load
# --------------------------------------------------------------------------
def wavelengths() -> np.ndarray:
    hdr = open(RAW2021 / "sample" / "tile.hdr").read()
    w = re.search(r"wavelength\s*=\s*\{([^}]*)\}", hdr).group(1)
    return np.array([float(x) for x in w.split(",")])


def _snv(A):
    return (A - A.mean(1, keepdims=True)) / np.maximum(A.std(1, keepdims=True), 1e-12)


def load_potato2021(sensor: str = "vnir", k: int = K_TILES, primary: bool = True):
    """One SNV signature per plant x session: mean over the selected tiles' plant-pixel means.

    k < K_TILES uses a subset of the sampled tiles (sample_rank 0 and 2 for k = 2), for the
    tile-sampling sensitivity analysis. ``primary`` keeps only the 47 labels seen in all sessions.
    """
    S = pd.read_csv(RAW2021 / "tile_selection.csv")
    if k == 2:
        S = S[S.sample_rank.isin([0, 2]) | (S.groupby(["session", "label"]).sample_rank.transform("max") < 2)]
    elif k != K_TILES:
        raise ValueError("k must be 2 or 4")
    rows, specs = [], []
    for (s, lab), g in S.groupby(["session", "label"], sort=True):
        means, w = [], []
        for r in g.itertuples(index=False):
            z = np.load(_tile_path(r))
            if int(z["n_plant_px"]) > 0:
                means.append(z["mean"])
                w.append(int(z["n_plant_px"]))
        if not means:
            continue
        rows.append({"label": lab, "session": int(s), "cultivar": g.cultivar.iloc[0], "treatment": g.treatment.iloc[0],
                     "water": g.water.iloc[0], "in_all_sessions": bool(g.in_all_sessions.iloc[0]), "n_tiles": len(means),
                     "plant_px": int(np.sum(w))})
        specs.append(np.mean(means, axis=0))
    md = pd.DataFrame(rows)
    R = np.asarray(specs)
    if primary:
        keep = md.in_all_sessions.to_numpy()
        md, R = md[keep].reset_index(drop=True), R[keep]
    wl = wavelengths()
    vn = np.arange(5, N_VNIR - 5)
    sw = np.arange(N_VNIR + 5, N_BANDS - 5)
    if sensor == "vnir":
        X, bands = _snv(R[:, vn]), wl[vn]
    elif sensor == "vnir+swir":
        X, bands = np.hstack([_snv(R[:, vn]), _snv(R[:, sw])]), wl[np.r_[vn, sw]]
    else:
        raise KeyError(sensor)
    md["plant_id"] = md.label
    md["sample_id"] = md.label + "|S" + md.session.astype(str)
    md["strat"] = md.cultivar + "_" + md.treatment
    return md, X, bands
