"""Lettuce drought multi-omics + hyperspectral supplement (extension E3).

Kandpal L.M. et al. (2026) Plant Phenomics 8(3):100223, doi:10.1016/j.plaphe.2026.100223 (CC BY 4.0).
Supplementary Data via Europe PMC (PMC13308413): mmc4.xlsx (metadata + per-plant median VNIR
spectra), mmc1.csv (RNA-seq, processed), mmc2.csv (metabolomics, Metabolon median-normalised).
Plan: docs/preregistration/lettuce_multiomics.md. Notes: data/external/lettuce_kandpal2026/README.md.
"""

from __future__ import annotations

import hashlib
import io
import os
import zipfile

import numpy as np
import pandas as pd

from plant_stress.utils.common import DATA

RAW = DATA / "external" / "lettuce_kandpal2026" / "data"  # git-ignored
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13308413/supplementaryFiles"
MD5 = "c87eed8e11a002201814f1c33b7f6cf5"
FILES = ("mmc1.csv", "mmc2.csv", "mmc4.xlsx")


def fetch_lettuce() -> str:
    import requests

    if all((RAW / f).exists() for f in FILES):
        return str(RAW)
    r = requests.get(URL, timeout=300)
    r.raise_for_status()
    if hashlib.md5(r.content).hexdigest() != MD5:
        raise OSError("supplement MD5 mismatch (the Europe PMC package may have changed)")
    os.makedirs(RAW, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        for f in FILES:
            (RAW / f).write_bytes(z.read(f))
    return str(RAW)


def _snv(A):
    return (A - A.mean(1, keepdims=True)) / np.maximum(A.std(1, keepdims=True), 1e-12)


def load_lettuce():
    """Return metadata (one row per plant) and the three modality matrices, row-aligned.

    meta columns: sample_id, exp, dat, treatment (Control/Drought), has_omics.
    Spectra (SNV) exist for all 156 plants; RNA and metabolome for the 129 omics plants
    (NaN rows otherwise). RNA: exact duplicate rows removed. Metabolome: raw median-normalised
    values (log2 and imputation happen inside training folds)."""
    S = pd.read_excel(RAW / "mmc4.xlsx", "HSI_Reflectance_Spectra_Median")
    band_cols = [c for c in S.columns if isinstance(c, (int, float))]
    meta = pd.DataFrame({"sample_id": S.sample_id, "exp": S.Exp.astype(int),
                         "dat": S.DAT.str.replace("DAT_", "").astype(int),
                         "treatment": S.sample_id.str.split("_").str[3]})
    assert set(meta.treatment) == {"Control", "Drought"}
    # label coding of the published tab: 1 = Control, 0 = Drought (verified against sample_id)
    assert ((S.label == 1) == (meta.treatment == "Control")).all()
    spec = _snv(S[band_cols].to_numpy(float))
    rna = pd.read_csv(RAW / "mmc1.csv", index_col=0)
    rna = rna[~rna.duplicated(keep="first")]
    met = pd.read_csv(RAW / "mmc2.csv", index_col=0)
    ids = meta.sample_id
    meta["has_omics"] = ids.isin(rna.columns) & ids.isin(met.columns)
    R = rna.reindex(columns=ids).T.to_numpy(float)
    M = met.reindex(columns=ids).T.to_numpy(float)
    meta["plant_id"] = meta.sample_id  # each sample is a distinct (destructively sampled) plant
    meta["strat"] = meta.exp.astype(str) + "_" + meta.dat.astype(str) + "_" + meta.treatment
    return meta, {"spectra": spec, "rna": R, "metabolome": M}, np.asarray(band_cols, float)
