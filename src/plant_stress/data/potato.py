"""External potato dataset: download, integrity check and loading.

Dataset: Lapajne J., Susič N., Vončina A., Žibrat U. (2024) Hyperspectral imaging
dataset of potato plants exposed to water-deficient and nematode induced stress.
Zenodo 10.5281/zenodo.14267877 (CC-BY-4.0). Label mapping and integrity findings:
``data/external/potato/README.md``.
"""

from __future__ import annotations

import hashlib
import json
import os
import zipfile

import numpy as np
import pandas as pd

from plant_stress.utils.common import CONFIG, POTATO_RAW

DAI = {1: 10, 2: 40, 3: 70}


def _md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_potato() -> str:
    """Download ``data.zip`` from Zenodo (MD5-verified) and extract it under data/external/potato/."""
    import requests

    cfg = CONFIG["external_dataset"]
    dest = os.path.dirname(POTATO_RAW)
    zpath = os.path.join(dest, "data.zip")
    if not (os.path.exists(zpath) and _md5(zpath) == cfg["md5"]):
        os.makedirs(dest, exist_ok=True)
        r = requests.get(cfg["url"], timeout=300)
        r.raise_for_status()
        with open(zpath + ".part", "wb") as fh:
            fh.write(r.content)
        os.replace(zpath + ".part", zpath)
    if _md5(zpath) != cfg["md5"]:
        raise OSError(f"MD5 mismatch for {zpath}")
    with zipfile.ZipFile(zpath) as zf:
        zf.extractall(dest)
    return POTATO_RAW


def snv_rows(A: np.ndarray) -> np.ndarray:
    return (A - A.mean(1, keepdims=True)) / np.maximum(A.std(1, keepdims=True), 1e-12)


def load_potato(sensor: str = "vnir") -> tuple[pd.DataFrame, np.ndarray, np.ndarray, dict]:
    """One SNV-normalised plant-mean signature per plant x session (duplicates averaged)."""
    RAW = POTATO_RAW
    meas = pd.read_excel(os.path.join(RAW, "measurements.xlsx"))
    meas["plant_id"] = meas["Pot"].astype(int)
    bands = np.asarray(json.load(open(os.path.join(RAW, "bands.json")))["SPECTRAL_BANDS"])
    rows, specs, audit = [], [], {"duplicate_rows": [], "raw_rows": {}}
    for k in (1, 2, 3):
        ids = pd.read_csv(os.path.join(RAW, f"imaging{k}", "labels.csv"), header=None, dtype=str)[0].str.strip().astype(int).to_numpy()
        v = pd.read_csv(os.path.join(RAW, f"imaging{k}", "signatures_vnir.csv"), header=None).to_numpy()
        s = pd.read_csv(os.path.join(RAW, f"imaging{k}", "signatures_swir.csv"), header=None).to_numpy()
        assert len(ids) == len(v) == len(s), f"imaging{k}: row mismatch"
        audit["raw_rows"][k] = int(len(ids))
        S = {"vnir": v, "swir": s, "vnir+swir": np.hstack([snv_rows(v), snv_rows(s)])}[sensor]
        S = snv_rows(S) if sensor != "vnir+swir" else S  # block-wise SNV for the concatenation
        for pid in np.unique(ids):
            m = ids == pid
            if m.sum() > 1:
                audit["duplicate_rows"].append({"session": k, "plant_id": int(pid), "n": int(m.sum()),
                                                "max_abs_diff_raw": float(np.abs(v[m][0] - v[m][1]).max())})
            rows.append({"plant_id": int(pid), "session": k, "dai": DAI[k], "n_raw_rows": int(m.sum())})
            specs.append(S[m].mean(0))  # duplicates (same plant, same session) are averaged
    md = pd.DataFrame(rows).merge(
        meas[["plant_id", "Treatment", "Watering", "Nematode", "Inoculum"]], on="plant_id", how="left", validate="many_to_one")
    assert md.Treatment.notna().all(), "plant without measurement row"
    md["sample_id"] = md.plant_id.astype(str) + "|DAI" + md.dai.astype(str)
    md["water_binary"] = md.Watering.map({"WW": "WW", "WD": "WD"})
    md["treatment10"] = md.Treatment
    md["session_date"] = "DAI" + md.dai.astype(str)  # used as test-session stratum
    nb = len(bands)
    audit["n_bands_total"], audit["band_range"] = int(nb), [float(bands[0]), float(bands[-1])]
    return md, np.asarray(specs), bands, audit
