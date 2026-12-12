"""ADA 2025 sugar beet (osnaData, CC BY 4.0): download, extraction and per-cube spectra.

Extension B (docs/preregistration/prospective_checklist_test.md, Amendment B-1).

Download rules (frozen in the amendment):
- 24 archives: the first 8 plants per bed of the seeded order (seed 20261210);
- each archive MD5-verified against the osnaData inventory;
- only the run folders for 25 Aug - 14 Sep are extracted: 15 h, else 16 h, else 14 h;
- the archive is then deleted.

Raw data stay under data/raw/ (git-ignored). Downloads are whole-file (the server ignores range
requests); an interrupted run restarts at the first unfinished archive.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import zipfile
from datetime import date, timedelta
from pathlib import Path

import numpy as np

from plant_stress.utils.common import ROOT

HOST = "https://osnadata.ub.uni-osnabrueck.de"
HSI_DOI = "doi:10.26249/FK2/PK9YDR"
ENV_DOI = "doi:10.26249/FK2/C0HOBN"
ENV_FILES = ["air_readings.parquet", "leaf_readings.parquet", "soil_readings.parquet",
             "metadata_rwc_par_en.xlsx"]
# Pinned 2026-12-12 to the commit that added the file (the only commit touching it); the SHA-256
# below is that of the copy used for every E6 result and of the file at this commit.
BLACK_REF_COMMIT = "313a2df832904b43d6731e9834ecef44b5b26bd1"
BLACK_REF_URL = (f"https://raw.githubusercontent.com/pippowell/ada2025/{BLACK_REF_COMMIT}/"
                 "analysis/hyperspectral/black_reference.npy")
BLACK_REF_SHA256 = "080ba7fd6cbeac861fc1ce4e6f070847223a3860f79e24997810b04a8aa8a4ea"
# Dataverse versions used (from the cached inventories): HSI v2.0 (released 2026-10-16),
# environment/metadata v1.0 (released 2026-06-29).
DATASET_VERSIONS = {"doi:10.26249/FK2/PK9YDR": "2.0", "doi:10.26249/FK2/C0HOBN": "1.0"}
RAW = ROOT / "data" / "raw" / "sugarbeet_ada2025"
SEED = 20261210
N_PER_BED = 8
BEDS = ("W1", "W2", "W3")
FIRST, LAST = date(2025, 8, 25), date(2025, 9, 14)
HOUR_PREF = ("15", "16", "14")


def _inventory(doi: str) -> list[dict]:
    cache = RAW / f"inventory_{doi.split('/')[-1]}.json"
    if not cache.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        subprocess.run(["curl", "-sf", "-o", str(cache),
                        f"{HOST}/api/datasets/:persistentId/?persistentId={doi}"], check=True)
    return [f["dataFile"] for f in json.loads(cache.read_text())["data"]["latestVersion"]["files"]]


def draw_order(plant_ids: list[str]) -> dict[str, list[str]]:
    """Seeded order per bed from plant IDs only: sorted by (row, column), permutation(72) per bed,
    one generator used in the order W1, W2, W3."""
    rng = np.random.default_rng(SEED)
    out = {}
    for b in BEDS:
        v = sorted((i.split("_")[1] for i in plant_ids if i.startswith(b + "_")),
                   key=lambda x: (x[0], int(x[1:])))
        out[b] = [v[k] for k in rng.permutation(len(v))]
    return out


def selected_plants(n_per_bed: int = N_PER_BED) -> list[str]:
    ids = [f["filename"][4:-4] for f in _inventory(HSI_DOI)]
    order = draw_order(ids)
    return [f"{b}_{p}" for b in BEDS for p in order[b][:n_per_bed]]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_black() -> np.ndarray:
    """Black (dark) reference, verified against the pinned checksum."""
    f = RAW / "black_reference.npy"
    if _sha256(f) != BLACK_REF_SHA256:
        raise RuntimeError("black_reference.npy does not match the pinned SHA-256")
    return np.load(f, allow_pickle=False).astype(np.float32)


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _curl(url: str, dest: Path, tries: int = 4) -> None:
    """Whole-file download to <dest>.part, renamed on success. The server ignores HTTP range
    requests, so resuming a partial file is impossible; interruption safety is per archive
    (a finished plant has a listing marker and is skipped on rerun)."""
    part = dest.with_name(dest.name + ".part")
    for k in range(tries):
        part.unlink(missing_ok=True)
        r = subprocess.run(["curl", "-sfL", "--retry", "3", "--retry-delay", "10",
                            "-o", str(part), url])
        if r.returncode == 0:
            part.replace(dest)
            return
    raise RuntimeError(f"download failed after {tries} tries: {url}")


def _days() -> list[str]:
    n = (LAST - FIRST).days + 1
    return [(FIRST + timedelta(d)).strftime("%Y_%m_%d") for d in range(n)]


def extract_runs(zpath: Path, plant: str, out: Path) -> dict:
    """Extract the selected run per day; return the archive listing summary."""
    z = zipfile.ZipFile(zpath)
    names = z.namelist()
    jp2 = {tuple(n.split("/")[1:3]) for n in names if n.endswith("hsi_000.jp2")}
    js = {tuple(n.split("/")[1:3]) for n in names if n.endswith("hsi_000.json")}
    runs = sorted(jp2 & js)                 # a run without its JSON (reference) cannot be calibrated
    incomplete = sorted((jp2 | js) - (jp2 & js))
    picked = {}
    for d in _days():
        hours = {h for (dd, h) in runs if dd == d}
        h = next((x for x in HOUR_PREF if x in hours), None)
        if h is None:
            continue
        for fn in ("hsi_000.jp2", "hsi_000.json"):
            member = f"{plant}/{d}/{h}/{fn}"
            target = out / plant / d / h / fn
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(z.read(member))
        picked[d] = h
    return {"plant": plant, "n_runs_in_archive": len(runs),
            "incomplete_runs": ["/".join(r) for r in incomplete],
            "runs": ["/".join(r) for r in runs], "picked": picked}


def download(n_per_bed: int = N_PER_BED) -> None:
    inv = {f["filename"]: f for f in _inventory(HSI_DOI)}
    zips, cubes, lst = RAW / "zips", RAW / "hsi", RAW / "listings"
    for p in (zips, cubes, lst):
        p.mkdir(parents=True, exist_ok=True)
    env = RAW / "environmental"
    env.mkdir(exist_ok=True)
    for f in _inventory(ENV_DOI):
        if f["filename"] in ENV_FILES:
            dest = env / f["filename"]
            if not dest.exists() or _md5(dest) != f["checksum"]["value"]:
                _curl(f"{HOST}/api/access/datafile/{f['id']}", dest)
                assert _md5(dest) == f["checksum"]["value"], f["filename"]
    bref = RAW / "black_reference.npy"
    if not bref.exists():
        _curl(BLACK_REF_URL, bref)
    if _sha256(bref) != BLACK_REF_SHA256:
        raise RuntimeError("black_reference.npy checksum mismatch with the pinned commit")
    log = RAW / "download_log.jsonl"
    for plant in selected_plants(n_per_bed):
        done = lst / f"{plant}.json"
        if done.exists():
            continue
        meta = inv[f"hsi_{plant}.zip"]
        zp = zips / meta["filename"]
        if not zp.exists() or zp.stat().st_size != meta["filesize"]:
            _curl(f"{HOST}/api/access/datafile/{meta['id']}", zp)
        md5 = _md5(zp)
        if md5 != meta["checksum"]["value"]:
            zp.unlink()
            raise RuntimeError(f"MD5 mismatch for {plant}; archive deleted, rerun to retry")
        summary = extract_runs(zp, plant, cubes)
        summary.update(md5=md5, bytes=meta["filesize"])
        done.write_text(json.dumps(summary))
        with open(log, "a") as fh:
            fh.write(json.dumps({"plant": plant, "bytes": meta["filesize"], "md5_ok": True,
                                 "n_days_picked": len(summary["picked"])}) + "\n")
        zp.unlink()
        print(f"{plant} done ({len(summary['picked'])} days)", flush=True)
    print("download complete", flush=True)


# ------------------------------------------------------------------------------------------
# Per-cube features (frozen preprocessing, plan "Fixed preprocessing" + Amendment B-1 checks)
INTERIM = ROOT / "data" / "interim" / "sugarbeet_ada2025"
WIN = slice(64, 192)          # central 128 x 128 px window
NDVI_PLANT, NDVI_BG, MIN_PLANT_PX = 0.4, 0.2, 200


def reflectance(raw: np.ndarray, meta: dict, black: np.ndarray) -> np.ndarray:
    """Flat-field correction C = (R - D) / (W*m - D). The cube (bands, rows, cols) is uint8 and is
    scaled by `input_scale` (255) as hyperio does. W (`reference_spectrum`) is stored in raw
    DN and is divided by 255 when its maximum exceeds 1 (hyperio
    `_canonicalize_reference_for_unit_cube`); D (`black_reference.npy`) is already on the unit
    scale."""
    R = raw.astype(np.float32) / float(meta.get("input_scale", 255.0))
    W = np.asarray(meta["reference_spectrum"], np.float32)
    if W.max() > 1.0:   # stored in raw DN; hyperio rescales it to the unit cube (/255)
        W = W / 255.0
    m = float(meta["reference_multiplier"])
    eps = float(meta.get("reference_eps", 1e-10))
    return (R - black[:, None, None]) / (W * m - black + eps)[:, None, None]


def cube_features(jp2: Path, black: np.ndarray) -> dict:
    import imagecodecs

    meta = json.loads(jp2.with_suffix(".json").read_text())
    raw = imagecodecs.jpeg2k_decode(jp2.read_bytes())
    if raw.shape[0] != 300:                 # (rows, cols, bands) -> (bands, rows, cols)
        raw = np.moveaxis(raw, -1, 0)
    wl = np.asarray(meta["wavelengths"], float)
    C = reflectance(raw[:, WIN, WIN], meta, black)
    red = C[(wl >= 660) & (wl <= 680)].mean(0)
    nir = C[(wl >= 790) & (wl <= 810)].mean(0)
    ndvi = (nir - red) / np.maximum(nir + red, 1e-6)
    band = (wl >= 400) & (wl <= 1000)
    plant, bg = ndvi > NDVI_PLANT, ndvi < NDVI_BG
    md = meta.get("metadata", {})
    if isinstance(md, str):
        import ast
        md = ast.literal_eval(md)
    W = np.asarray(meta["reference_spectrum"], float)[band]
    return {
        "n_plant_px": int(plant.sum()), "n_bg_px": int(bg.sum()),
        "plant": np.median(C[band][:, plant], axis=1) if plant.sum() else np.full(band.sum(), np.nan),
        "bg": np.median(C[band][:, bg], axis=1) if bg.sum() else np.full(band.sum(), np.nan),
        "ref": W / W.mean(),
        "raw_saturated_frac": float((raw[:, WIN, WIN] == 255).mean()),
        "timestamp": float(md.get("timestamp", np.nan)), "robot_x": md.get("x"), "robot_y": md.get("y"),
        "wl": wl[band],
    }


def build_features() -> None:
    """One row per plant x date (selected run) -> data/interim (git-ignored).

    Only the frozen subset (selected_plants()) is used; a missing listing is an error and any
    extra listing on disk is ignored and reported, never silently included."""
    import pandas as pd

    black = load_black()
    rows, P, B, Rf = [], [], [], []
    wl = None
    frozen = selected_plants()
    on_disk = {p.stem for p in (RAW / "listings").glob("*.json")}
    missing = [p for p in frozen if p not in on_disk]
    if missing:
        raise RuntimeError(f"listings missing for frozen plants: {missing}")
    extra = sorted(on_disk - set(frozen))
    if extra:
        print(f"ignoring listings outside the frozen subset: {extra}", flush=True)
    for plant in sorted(frozen):
        s = json.loads((RAW / "listings" / f"{plant}.json").read_text())
        assert s["plant"] == plant
        for d, h in sorted(s["picked"].items()):
            f = cube_features(RAW / "hsi" / plant / d / h / "hsi_000.jp2", black)
            wl = f.pop("wl")
            P.append(f.pop("plant"))
            B.append(f.pop("bg"))
            Rf.append(f.pop("ref"))
            rows.append({"plant_id": plant, "bed": plant.split("_")[0], "position": plant.split("_")[1],
                         "date": d, "hour": h, **f})
    INTERIM.mkdir(parents=True, exist_ok=True)
    meta = pd.DataFrame(rows)
    meta.to_csv(INTERIM / "cube_meta.csv", index=False)
    np.savez_compressed(INTERIM / "spectra.npz", plant=np.array(P), bg=np.array(B), ref=np.array(Rf), wl=wl)
    print("features", meta.shape, flush=True)


def provenance():
    """Dataset versions, inventory checksums, per-archive MD5 and extraction summary."""
    import pandas as pd

    rows = []
    for doi in (HSI_DOI, ENV_DOI):
        f = RAW / f"inventory_{doi.split('/')[-1]}.json"
        v = json.loads(f.read_text())["data"]["latestVersion"]
        rows.append({"item": f"inventory {doi}", "version": f"{v['versionNumber']}.{v['versionMinorNumber']}",
                     "released": v.get("releaseTime"), "sha256_or_md5": _sha256(f), "detail": f"{len(v['files'])} files"})
    rows.append({"item": "black_reference.npy", "version": f"github pippowell/ada2025@{BLACK_REF_COMMIT}",
                 "released": "", "sha256_or_md5": _sha256(RAW / "black_reference.npy"), "detail": "SHA-256, pinned"})
    for f in _inventory(ENV_DOI):
        if f["filename"] in ENV_FILES:
            rows.append({"item": f["filename"], "version": DATASET_VERSIONS[ENV_DOI], "released": "",
                         "sha256_or_md5": f["checksum"]["value"], "detail": "MD5 from inventory; verified on download"})
    for plant in selected_plants():
        s = json.loads((RAW / "listings" / f"{plant}.json").read_text())
        rows.append({"item": f"hsi_{plant}.zip", "version": DATASET_VERSIONS[HSI_DOI], "released": "",
                     "sha256_or_md5": s["md5"], "detail": f"MD5 verified; {s['n_runs_in_archive']} complete runs; "
                     f"{len(s['picked'])} days extracted; {len(s['incomplete_runs']) if 'incomplete_runs' in s else 'not recorded (listing predates field)'} "
                     "incomplete runs; archive deleted"})
    from plant_stress.utils.common import TABLES
    out = TABLES / "sugarbeet"
    out.mkdir(parents=True, exist_ok=True)
    P = pd.DataFrame(rows)
    P.to_csv(out / "provenance.csv", index=False)
    return P
