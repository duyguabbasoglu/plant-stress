"""Build the analysis dataset from the harvested Zenodo files.

What one row is
---------------
One row = one hyperspectral **acquisition** = one image of one plant on one
date, represented by the mean reflectance of its ROI (204 bands). This is the
finest unit that is defensible as a statistical observation; see
``docs/METHODOLOGY.md``.

Where each field comes from
---------------------------
species, treatment   directory names (``Annual_Sowthistle_Data``, ``drought`` …)
session_folder       directory name (``Jan6``, ``Data_Feb5`` …)
capture_id           Specim IQ session counter in the file name
acquisition_datetime ``metadata/<id>.xml`` ``datetime`` key (authoritative)
description_code     ``metadata/<id>.xml`` ``description`` key (label cross-check)
wavelengths          ``results/REFLECTANCE_<id>.hdr``
spectrum             ``summary_metrics/average_reflectance/*_mean_spectrum.csv``
NDVI/RedEdge/PRI/…   ``summary_metrics/*_MeanMetrics/meanMetrics_*.csv``
SpectralEntropy      ``summary_metrics/all_mean_metrics.csv``

Nothing here is fabricated: any field that cannot be read from the repository is
left missing rather than imputed.
"""

from __future__ import annotations

import glob
import os
import re
from datetime import datetime

import numpy as np
import pandas as pd

from plant_stress.utils.common import PROCESSED, RAW_PRODUCTS

SPECIES_DIR = {
    "Annual_Sowthistle_Data": "annual_sowthistle",
    "Little_Mallow_Data": "little_mallow",
}
TREATMENTS = ["standard", "drought", "overwater", "highfert", "lowfert"]

# The description string written on the camera at capture time. It encodes
# species + treatment (never a plant number) and is spelled inconsistently, so
# we normalise it and use it purely as an independent check on the folder label.
DESCRIPTION_CODES = {
    # little mallow
    "dlm": ("little_mallow", "drought"),
    "lmd": ("little_mallow", "drought"),
    "slm": ("little_mallow", "standard"),
    "lmstd": ("little_mallow", "standard"),
    "lmstandard": ("little_mallow", "standard"),
    "lflm": ("little_mallow", "lowfert"),
    "lmnf": ("little_mallow", "lowfert"),
    "lmlf": ("little_mallow", "lowfert"),
    "hflm": ("little_mallow", "highfert"),
    "lmhf": ("little_mallow", "highfert"),
    "lmef": ("little_mallow", "highfert"),
    "owlm": ("little_mallow", "overwater"),
    "lmow": ("little_mallow", "overwater"),
    # "OWM" = overwater mallow; "M" alone is too short to be a safe species
    # token in the compositional decoder, so it is listed explicitly.
    "owm": ("little_mallow", "overwater"),
    "mow": ("little_mallow", "overwater"),
    # annual sowthistle
    "das": ("annual_sowthistle", "drought"),
    "asd": ("annual_sowthistle", "drought"),
    "sas": ("annual_sowthistle", "standard"),
    "asstd": ("annual_sowthistle", "standard"),
    "lfas": ("annual_sowthistle", "lowfert"),
    "asnf": ("annual_sowthistle", "lowfert"),
    "aslf": ("annual_sowthistle", "lowfert"),
    "hfas": ("annual_sowthistle", "highfert"),
    "ashf": ("annual_sowthistle", "highfert"),
    "asef": ("annual_sowthistle", "highfert"),
    "owas": ("annual_sowthistle", "overwater"),
    "asow": ("annual_sowthistle", "overwater"),
}


# ---------------------------------------------------------------------------
# Low-level parsers
# ---------------------------------------------------------------------------
def parse_envi_header(path: str) -> dict:
    """Parse the subset of ENVI header fields we need, including wavelengths."""
    txt = open(path, encoding="latin-1").read()
    out: dict = {}
    for key in ("samples", "lines", "bands", "data type", "header offset"):
        m = re.search(rf"^{key}\s*=\s*(\d+)", txt, re.M)
        if m:
            out[key.replace(" ", "_")] = int(m.group(1))
    for key in ("interleave", "sensor type", "acquisition date", "errors"):
        m = re.search(rf"^{key}\s*=\s*(.+)$", txt, re.M)
        if m:
            out[key.replace(" ", "_")] = m.group(1).strip()
    for key in ("latitude", "longitude", "tint", "fps"):
        m = re.search(rf"^{key}\s*=\s*([-\d.]+)", txt, re.M)
        if m:
            out[key] = float(m.group(1))
    m = re.search(r"wavelength\s*=\s*\{(.*?)\}", txt, re.S)
    if m:
        out["wavelengths"] = np.array(
            [float(v) for v in m.group(1).replace("\n", "").split(",") if v.strip()]
        )
    return out


def parse_specim_metadata(path: str) -> dict:
    """Parse the Specim IQ ``metadata/<id>.xml`` sidecar."""
    txt = open(path, encoding="utf-8", errors="replace").read()

    def field(name: str) -> str | None:
        m = re.search(rf'field="{name}"[^>]*>(.*?)</key>', txt, re.S)
        return m.group(1).strip() if m else None

    dt_raw = field("datetime")
    dt = None
    if dt_raw:
        try:
            dt = datetime.strptime(dt_raw.split("+")[0].strip(), "%d %b %Y %H:%M:%S")
        except ValueError:
            dt = None
    return {
        "acquisition_datetime": dt,
        "acquisition_datetime_raw": dt_raw,
        "description_raw": field("description"),
        "integration_time": field("integration_time"),
        "latitude": field("latitude"),
        "longitude": field("longitude"),
        "serial_no": field("serial_no"),
        "calibration_check": field("calibration_check"),
        "wr_mode": field("WR_mode"),
        "datacube_angle": field("datacube_angle"),
    }


# Operator-typed abbreviations observed in the ``description`` field, split into
# a species part and a treatment part. The field is free text and was typed
# inconsistently (case, order, spelling, optional boilerplate), so we decode it
# compositionally and refuse to guess when the result is ambiguous.
_SPECIES_TOKENS = [
    ("annualsowthistle", "annual_sowthistle"),
    ("sowthistle", "annual_sowthistle"),
    ("littlemallow", "little_mallow"),
    ("mallow", "little_mallow"),
    ("ast", "annual_sowthistle"),
    ("as", "annual_sowthistle"),
    ("lm", "little_mallow"),
]
_TREATMENT_TOKENS = [
    ("overwatered", "overwater"),
    ("overwater", "overwater"),
    ("highfert", "highfert"),
    ("excessfert", "highfert"),
    ("nofert", "lowfert"),
    ("lowfert", "lowfert"),
    ("drought", "drought"),
    ("standard", "standard"),
    ("ow", "overwater"),
    ("hf", "highfert"),
    ("ef", "highfert"),
    ("nf", "lowfert"),
    ("lf", "lowfert"),
    ("std", "standard"),
    ("d", "drought"),
    ("s", "standard"),
]
_BOILERPLATE = re.compile(
    r"thespectralimageisrecordedinthedefaultrecordingmode(and)?(is)?", re.I
)


def normalise_description(raw: str | None) -> tuple[str | None, str | None, str | None]:
    """Map a free-text camera description to (code, species, treatment).

    The string is reduced to letters, stripped of the camera's boilerplate, then
    decoded compositionally: the longest matching species token is removed and
    the remainder is matched against treatment tokens. This recovers codes such
    as ``SAS`` (standard / annual sowthistle), ``ASTDrought``, ``LMNF`` and
    ``OverwateredAS``.

    Returns ``(code, None, None)`` when no unambiguous decoding exists, so the
    undecodable cases surface in the audit rather than being silently guessed.
    """
    if not raw:
        return None, None, None
    s = re.sub(r"[^A-Za-z]", "", raw).lower()
    s = _BOILERPLATE.sub("", s)
    if not s:
        return None, None, None
    if s in DESCRIPTION_CODES:  # explicit overrides win
        sp, tr = DESCRIPTION_CODES[s]
        return s, sp, tr
    species = None
    rest = s
    for token, name in _SPECIES_TOKENS:
        if token in rest:
            species = name
            rest = rest.replace(token, "", 1)
            break
    treatment = None
    for token, name in _TREATMENT_TOKENS:
        if rest == token or rest.startswith(token) or rest.endswith(token):
            treatment = name
            break
    # A leftover that still contains a second, different treatment token is
    # contradictory (e.g. "nfstd"); decline to decode it.
    if treatment is not None:
        others = {
            name
            for token, name in _TREATMENT_TOKENS
            if len(token) > 2 and token in rest and name != treatment
        }
        if others:
            treatment = None
    if species is None or treatment is None:
        return s, None, None
    return s, species, treatment


def read_mean_spectrum(path: str) -> np.ndarray:
    """Read a ``*_mean_spectrum.csv`` (a single comma-separated row)."""
    txt = open(path).read().strip()
    vals = [float(v) for v in txt.replace("\n", ",").split(",") if v.strip()]
    return np.asarray(vals, dtype=np.float64)


def read_mean_metrics(path: str) -> dict:
    df = pd.read_csv(path)
    return {c: float(df[c].iloc[0]) for c in df.columns}


# ---------------------------------------------------------------------------
# Metadata assembly
# ---------------------------------------------------------------------------
def _session_label(folder: str) -> str:
    return folder.replace("Data_", "")


def build_metadata(raw_root: str = RAW_PRODUCTS) -> pd.DataFrame:
    """Walk the harvested tree and assemble one row per acquisition."""
    rows = []
    pattern = os.path.join(raw_root, "Publish_Data", "*", "*", "*", "*", "metadata", "*.xml")
    for xml in sorted(glob.glob(pattern)):
        parts = os.path.relpath(xml, raw_root).split(os.sep)
        # Publish_Data / <species> / <treatment> / <session> / <capture> / metadata / x.xml
        species_dir, treatment, session_folder, capture_id = parts[1], parts[2], parts[3], parts[4]
        if species_dir not in SPECIES_DIR or treatment not in TREATMENTS:
            continue
        species = SPECIES_DIR[species_dir]
        meta = parse_specim_metadata(xml)
        code, code_species, code_treatment = normalise_description(meta["description_raw"])
        capture_dir = os.path.dirname(os.path.dirname(xml))
        hdr = os.path.join(capture_dir, "results", f"REFLECTANCE_{capture_id}.hdr")
        hdr_info = parse_envi_header(hdr) if os.path.exists(hdr) else {}
        rows.append(
            {
                "species": species,
                "treatment": treatment,
                "session_folder": session_folder,
                "session": _session_label(session_folder),
                "capture_id": capture_id,
                "sample_id": f"{species}|{treatment}|{_session_label(session_folder)}|{capture_id}",
                "acquisition_datetime": meta["acquisition_datetime"],
                "acquisition_date": (
                    meta["acquisition_datetime"].date().isoformat()
                    if meta["acquisition_datetime"]
                    else None
                ),
                "hdr_acquisition_date": hdr_info.get("acquisition_date"),
                "description_raw": meta["description_raw"],
                "description_code": code,
                "description_species": code_species,
                "description_treatment": code_treatment,
                "n_bands": hdr_info.get("bands"),
                "samples": hdr_info.get("samples"),
                "lines": hdr_info.get("lines"),
                "integration_time": meta["integration_time"],
                "latitude": meta["latitude"],
                "longitude": meta["longitude"],
                "calibration_check": meta["calibration_check"],
                "serial_no": meta["serial_no"],
                "metadata_file": os.path.relpath(xml, raw_root),
                "hdr_file": os.path.relpath(hdr, raw_root) if os.path.exists(hdr) else None,
            }
        )
    df = pd.DataFrame(rows)
    if df.empty:
        return df

    # Attach the published processed products.
    spec_paths, metric_paths = {}, {}
    for p in glob.glob(
        os.path.join(raw_root, "Publish_Data", "*", "*", "summary_metrics", "average_reflectance", "*.csv")
    ):
        parts = os.path.relpath(p, raw_root).split(os.sep)
        sp, tr = SPECIES_DIR.get(parts[1]), parts[2]
        cid = re.search(r"REFLECTANCE_(\d+)_mean_spectrum", os.path.basename(p)).group(1)
        spec_paths[(sp, tr, cid)] = p
    for p in glob.glob(
        os.path.join(raw_root, "Publish_Data", "*", "*", "summary_metrics", "*MeanMetrics", "*.csv")
    ):
        parts = os.path.relpath(p, raw_root).split(os.sep)
        sp, tr = SPECIES_DIR.get(parts[1]), parts[2]
        cid = re.search(r"REFLECTANCE_(\d+)", os.path.basename(p)).group(1)
        metric_paths[(sp, tr, cid)] = p

    df["spectrum_file"] = [
        os.path.relpath(spec_paths[k], raw_root) if (k := (r.species, r.treatment, r.capture_id)) in spec_paths else None
        for r in df.itertuples()
    ]
    df["metrics_file"] = [
        os.path.relpath(metric_paths[k], raw_root) if (k := (r.species, r.treatment, r.capture_id)) in metric_paths else None
        for r in df.itertuples()
    ]

    # Published per-treatment aggregate table (adds SpectralEntropy).
    ent = {}
    for p in glob.glob(os.path.join(raw_root, "Publish_Data", "*", "*", "summary_metrics", "all_mean_metrics.csv")):
        parts = os.path.relpath(p, raw_root).split(os.sep)
        sp, tr = SPECIES_DIR.get(parts[1]), parts[2]
        t = pd.read_csv(p)
        for _, r in t.iterrows():
            cid = str(r["Sample"]).split("_")[-1]
            ent[(sp, tr, cid)] = r.to_dict()
    for col in ("NDVI", "RedEdge", "PRI", "BandRatio_700_670", "SpectralEntropy"):
        df[f"published_{col}"] = [
            ent.get((r.species, r.treatment, r.capture_id), {}).get(col, np.nan) for r in df.itertuples()
        ]

    # ---- session definition: folder-authoritative, clock-independent ----
    # 26 of 240 captures carry an instrument timestamp that is a day/month
    # transposition of their folder-labelled date (folder ``Jan6`` -> recorded
    # 01-06-2024; folder ``Jan9`` -> recorded 01-09-2025), identically in the
    # XML sidecar and the ENVI header, i.e. the camera clock was misconfigured
    # for part of two sessions. Folder membership is therefore authoritative for
    # *grouping*, the calendar date of a session is the modal instrument
    # timestamp within that folder, and deviating captures are flagged rather
    # than silently trusted or dropped.
    df["capture_timestamp_date"] = df["acquisition_date"]
    consensus = (
        df.dropna(subset=["capture_timestamp_date"])
        .groupby(["species", "session"])["capture_timestamp_date"]
        .agg(lambda s: s.value_counts().idxmax())
        .rename("session_date")
        .reset_index()
    )
    df = df.merge(consensus, on=["species", "session"], how="left")
    df["clock_anomaly"] = df["capture_timestamp_date"].notna() & (
        df["capture_timestamp_date"] != df["session_date"]
    )
    # Downstream grouping uses ``acquisition_date``; make it the session-level
    # consensus date so a faulty clock cannot fragment a session into two groups.
    df["acquisition_date"] = df["session_date"]

    order = df[["species", "session", "session_date"]].drop_duplicates().sort_values(
        ["species", "session_date"]
    )
    order["session_index"] = order.groupby("species").cumcount()
    df = df.merge(order[["species", "session", "session_index"]], on=["species", "session"], how="left")

    # Within-session imaging order. The Specim IQ capture counter increases
    # monotonically within a recording session and is unaffected by the clock
    # fault, so it is a more reliable ordering than the timestamp. Whether this
    # order tracks a fixed physical plant is TESTED, never assumed (see
    # src/plant_stress/data/build_metadata.py and docs/DATASET_AUDIT.md).
    df["capture_number"] = pd.to_numeric(df["capture_id"], errors="coerce")
    df = df.sort_values(
        ["species", "treatment", "session_index", "capture_number"]
    ).reset_index(drop=True)
    df["within_session_rank"] = df.groupby(
        ["species", "treatment", "session_index"]
    ).cumcount()
    df["putative_plant_id"] = (
        df["species"] + "|" + df["treatment"] + "|p" + (df["within_session_rank"] + 1).astype("Int64").astype(str)
    )
    df["label_matches_description"] = np.where(
        df["description_treatment"].isna(), pd.NA, df["description_treatment"] == df["treatment"]
    )
    return df


def load_spectra(df: pd.DataFrame, raw_root: str = RAW_PRODUCTS) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(X, wavelengths)`` for the rows of ``df`` that have a spectrum."""
    wl = None
    for f in df["hdr_file"].dropna():
        info = parse_envi_header(os.path.join(raw_root, f))
        if "wavelengths" in info:
            wl = info["wavelengths"]
            break
    X = np.vstack(
        [read_mean_spectrum(os.path.join(raw_root, f)) for f in df["spectrum_file"]]
    )
    return X, wl


def band_quality(X: np.ndarray, wl: np.ndarray, min_neighbour_corr: float = 0.90,
                 roughness_factor: float = 60.0) -> tuple[np.ndarray, pd.DataFrame]:
    """Flag detector bands that are not measuring the same scene as their neighbours.

    Adjacent VNIR bands of a vegetation spectrum are almost perfectly correlated
    across samples (r > 0.99 throughout this dataset). Two diagnostics catch
    bands that are not:

    * **neighbour correlation** — the correlation of a band with its neighbour
      across acquisitions. The final band (1003.58 nm) scores 0.18 while every
      other band exceeds 0.97, and its mean reflectance is less than half that
      of its neighbours: it is a truncated/invalid detector column.
    * **spectral roughness** — mean |x − median filter(x)| per band. The first
      band (397.32 nm) is ~150x the median roughness, at the low-sensitivity
      edge of the sensor.

    This matters beyond cosmetics: SNV divides each spectrum by its standard
    deviation *across bands*, so a single wild band perturbs every normalised
    value. Excluded bands are reported, never silently dropped.

    **On the roughness threshold.** It is deliberately loose (60x the median).
    The NIR plateau beyond ~930 nm is genuinely noisier than the smooth visible
    region while remaining perfectly valid (neighbour correlations there exceed
    0.99), so a tight global threshold would discard a whole physically
    meaningful region rather than a defective one. At 60x, exactly three bands
    are removed - 397.32 and 400.20 nm at the sensor's low-sensitivity blue
    edge, and the invalid 1003.58 nm column - and every band between 47x and
    75x gives the identical result, so the choice is not delicately tuned.
    """
    from scipy.signal import medfilt

    n_bands = X.shape[1]
    corr = np.ones(n_bands)
    for b in range(n_bands):
        nb = b - 1 if b > 0 else b + 1
        c = np.corrcoef(X[:, b], X[:, nb])[0, 1]
        corr[b] = 0.0 if not np.isfinite(c) else c
    smooth = np.apply_along_axis(lambda r: medfilt(r, 7), 1, X)
    rough = np.abs(X - smooth).mean(axis=0)
    rough_thresh = roughness_factor * float(np.median(rough))
    keep = (corr >= min_neighbour_corr) & (rough <= rough_thresh)
    diag = pd.DataFrame(
        {
            "band": np.arange(n_bands),
            "wavelength_nm": wl,
            "neighbour_corr": corr,
            "roughness": rough,
            "mean_reflectance": X.mean(axis=0),
            "keep": keep,
        }
    )
    return keep, diag


def load_dataset(
    processed_dir: str = PROCESSED, apply_band_mask: bool = True
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Load the cached analysis dataset written by ``scripts/01_prepare_data.py --stage metadata``.

    By default the band-quality mask computed in that script is applied, so all
    downstream experiments share one canonical band set. Pass
    ``apply_band_mask=False`` to obtain the full, unmodified 204-band matrix as
    published.
    """
    md = pd.read_csv(os.path.join(processed_dir, "metadata.csv"))
    X = np.load(os.path.join(processed_dir, "spectra.npy"))
    wl = np.load(os.path.join(processed_dir, "wavelengths.npy"))
    if len(md) != X.shape[0]:
        raise RuntimeError(f"metadata rows ({len(md)}) != spectra rows ({X.shape[0]})")
    mask_path = os.path.join(processed_dir, "band_mask.npy")
    if apply_band_mask and os.path.exists(mask_path):
        keep = np.load(mask_path)
        X, wl = X[:, keep], wl[keep]
    return md, X, wl
