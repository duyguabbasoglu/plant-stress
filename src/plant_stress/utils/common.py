"""Shared utilities: paths, configuration, reproducibility, logging and result persistence.

Every path is an absolute :class:`pathlib.Path` derived from the repository root, so modules
and scripts behave identically from any working directory. Importing this module has no side
effects on disk: directories are created by the functions that write into them.

The repository root is the parent of the installed package's ``src/`` directory. Set
``PLANT_STRESS_ROOT`` to override it (useful when the package is installed non-editable and
the data/outputs trees live elsewhere).
"""

from __future__ import annotations

import json
import logging
import os
import platform
import random
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import yaml

# .../<ROOT>/src/plant_stress/utils/common.py
ROOT = Path(os.environ.get("PLANT_STRESS_ROOT", Path(__file__).resolve().parents[3]))
CONFIG_PATH = ROOT / "configs" / "default.yaml"
with open(CONFIG_PATH) as _fh:
    CONFIG: dict = yaml.safe_load(_fh)

SEED = int(CONFIG["seed"])  # fixed project-wide seed

# ---- data -------------------------------------------------------------------
DATA = ROOT / "data"
RAW = DATA / "raw"  # git-ignored, reproducible with scripts/01_prepare_data.py
RAW_PRODUCTS = RAW / "zenodo_products"  # selectively fetched processed products
ZIP_CACHE = RAW / "_zipcache"  # cached ZIP central directory
CUBES = RAW / "masked_cubes"  # 240 masked cubes (4.7 GB)
ROI_PIXELS = DATA / "interim" / "roi_pixels"  # compact ROI pixel records (1.7 GB)
PROCESSED = DATA / "processed"  # git-ignored: spectra, metadata, band mask
FEATURES = PROCESSED / "features"  # git-ignored: acquisition-level feature matrices
POTATO_RAW = DATA / "external" / "potato" / "data"  # git-ignored

# ---- outputs ----------------------------------------------------------------
OUTPUTS = ROOT / "outputs"
FIGURES = OUTPUTS / "figures"
FIGURES_SUPP = FIGURES / "supplement"
TABLES = OUTPUTS / "tables"  # main tables + key_numbers.csv
TABLES_AUDIT = TABLES / "data_audit"
TABLES_EDA = TABLES / "eda"
TABLES_VARIANCE = TABLES / "variance_partition"
TABLES_SHIFT = TABLES / "shift"
TABLES_REPR = TABLES / "representations"
TABLES_DEEP = TABLES / "deep"
TABLES_POTATO = TABLES / "potato"
TABLES_PROBE = TABLES / "probe"
TABLES_ERRORS = TABLES / "error_analysis"
LOGS = OUTPUTS / "logs"  # git-ignored run records
DOCS = ROOT / "docs"


def set_seed(seed: int = SEED) -> None:
    """Seed every RNG we rely on. Call at the top of every script."""
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
    try:
        import torch
    except ImportError:
        return
    torch.manual_seed(seed)
    if torch.backends.mps.is_available():
        torch.mps.manual_seed(seed)


def get_logger(name: str, logfile: str | None = None) -> logging.Logger:
    logger = logging.getLogger(name)
    if logger.handlers:
        return logger
    logger.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s | %(levelname)-7s | %(message)s", "%H:%M:%S")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    if logfile:
        LOGS.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(LOGS / logfile, mode="w")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    return logger


def environment_report() -> dict[str, Any]:
    """Capture everything needed to reproduce a run."""
    import sklearn

    rep = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "machine": platform.machine(),
        "numpy": np.__version__,
        "sklearn": sklearn.__version__,
        "seed": SEED,
    }
    for mod in ("scipy", "pandas", "matplotlib", "umap", "torch"):
        try:
            rep[mod] = __import__(mod).__version__
        except ImportError:
            rep[mod] = None
    try:
        rep["git_commit"] = (
            subprocess.check_output(
                ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, stderr=subprocess.DEVNULL
            )
            .decode()
            .strip()
        )
    except (OSError, subprocess.SubprocessError):
        rep["git_commit"] = None
    return rep


def save_json(obj: Any, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    def _default(o):
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)

    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=_default)
    return path


def save_table(df, name: str, index: bool = False) -> Path:
    """Persist a results table as CSV under outputs/tables (``name`` may include a subfolder)."""
    path = TABLES / (name if name.endswith(".csv") else name + ".csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=index)
    return path


@dataclass(frozen=True)
class Palette:
    """Colour-blind-safe palette used consistently across all figures."""

    treatments = {
        "standard": "#4C72B0",
        "drought": "#C44E52",
        "overwater": "#55A868",
        "highfert": "#8172B2",
        "lowfert": "#CCB974",
    }
    species = {"annual_sowthistle": "#0173B2", "little_mallow": "#DE8F05"}
    binary = {"control": "#4C72B0", "stressed": "#C44E52"}


PALETTE = Palette()

TREATMENT_LABELS = {
    "standard": "Standard (control)",
    "drought": "Drought",
    "overwater": "Overwatering",
    "highfert": "Excess fertilizer",
    "lowfert": "No fertilizer",
}

SPECIES_LABELS = {
    "annual_sowthistle": "Annual sowthistle (S. oleraceus)",
    "little_mallow": "Little mallow (M. parviflora)",
}

SPECIES_SHORT = {"annual_sowthistle": "AS", "little_mallow": "LM"}
