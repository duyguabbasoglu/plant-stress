"""Maize drought, VIB-UGent PHENOVISION processed hyperspectral data (extension E4).

Mertens S. et al. (2023) Plant Methods 19:132, doi:10.1186/s13007-023-01102-1 (CC BY 4.0).
Data: Zenodo 10.5281/zenodo.7807989 (CC BY 4.0), processed_data.7z (12.9 MB).
Plan: docs/preregistration/maize_vib_independent_lab.md. Notes: data/external/maize_vib2023/README.md.
"""

from __future__ import annotations

import hashlib
import os

import numpy as np
import pandas as pd

from plant_stress.utils.common import DATA

RAW = DATA / "external" / "maize_vib2023" / "data"  # git-ignored
URL = "https://zenodo.org/records/7807989/files/processed_data.7z?download=1"
MD5 = "de69218bb8e260bf50dbf3ec3f82076b"
TF = "TF_VNIR_intermediateLight_opt_dist_mean_sd.txt"
DR = "DR_VNIR_intermediateLight_opt_dist_mean.txt"


def fetch_maize() -> str:
    """Download processed_data.7z and extract the two VNIR tables (needs `7z` or py7zr)."""
    if (RAW / TF).exists() and (RAW / DR).exists():
        return str(RAW)
    import requests

    os.makedirs(RAW, exist_ok=True)
    arc = RAW / "processed_data.7z"
    r = requests.get(URL, timeout=600)
    r.raise_for_status()
    if hashlib.md5(r.content).hexdigest() != MD5:
        raise OSError("processed_data.7z MD5 mismatch")
    arc.write_bytes(r.content)
    try:
        import py7zr

        with py7zr.SevenZipFile(arc) as z:
            z.extractall(RAW.parent / "_x")
    except ImportError as exc:
        raise OSError(f"extract {arc} with 7z into {RAW} (py7zr not installed)") from exc
    for f in (TF, DR):
        os.replace(next((RAW.parent / "_x").rglob(f)), RAW / f)
    return str(RAW)


def _snv(A):
    return (A - A.mean(1, keepdims=True)) / np.maximum(A.std(1, keepdims=True), 1e-12)


def _pot_date(path, extra):
    """Long table -> one row per pot x calendar date; images of the same pot-date are averaged
    weighted by plant-pixel count (pixelNumber is constant across bands within an image)."""
    L = pd.read_csv(path, sep="\t")
    L["w"] = L.pixelNumber * L.mean_refl
    keys = ["treat", "potNumber", "date"] + extra
    G = L.groupby(keys + ["wvl"]).agg(w=("w", "sum"), n=("pixelNumber", "sum")).reset_index()
    G["refl"] = G.w / G.n
    W = G.pivot_table(index=keys, columns="wvl", values="refl").reset_index()
    n_img = L.drop_duplicates(["potNumber", "date", "time"]).groupby(["potNumber", "date"]).size()
    W["n_images"] = W.set_index(["potNumber", "date"]).index.map(n_img).to_numpy()
    return W


def load_maize(experiment: str = "TF", min_day: int | None = 5, day: int | None = None):
    """Return (meta, X_snv, wavelengths).

    TF meta: sample_id, pot, genotype, treatment (control/drought), date, day (after V5), week_block.
    DR meta: sample_id, pot, genotype='B104', treatment (WW -> control, any WD -> drought), level, date.
    ``min_day`` / ``day`` filter TF rows on days after V5 (``day`` = exact value, for the day-0 control)."""
    if experiment == "TF":
        W = _pot_date(RAW / TF, ["genotype", "day"])
        if day is not None:
            W = W[W.day == day]
        elif min_day is not None:
            W = W[W.day >= min_day]
        wk = pd.to_datetime(W.date.astype(str), format="%y%m%d").dt.isocalendar().week.astype(int)
        meta = pd.DataFrame({"pot": W.potNumber.astype(str).to_numpy(), "genotype": W.genotype.to_numpy(),
                             "treatment": np.where(W.treat == "Control", "control", "drought"),
                             "date": W.date.to_numpy(), "day": W.day.to_numpy(),
                             "week_block": np.minimum(wk, 22).to_numpy()})
        assert set(W.treat) <= {"Control", "V5_severe"}
    elif experiment == "DR":
        W = _pot_date(RAW / DR, [])
        meta = pd.DataFrame({"pot": "DR" + W.potNumber.astype(str).to_numpy(), "genotype": "B104",
                             "treatment": np.where(W.treat == "WW", "control", "drought"),
                             "level": W.treat.to_numpy(), "date": W.date.to_numpy()})
    else:
        raise KeyError(experiment)
    band_cols = [c for c in W.columns if not isinstance(c, str)]
    wl, X = np.asarray(band_cols, float), W[band_cols].to_numpy(float)
    meta["sample_id"] = meta.pot + "|" + meta.date.astype(str)
    meta["n_images"] = W.n_images.to_numpy()
    assert meta.sample_id.is_unique and np.isfinite(X).all()
    return meta.reset_index(drop=True), _snv(X), wl
