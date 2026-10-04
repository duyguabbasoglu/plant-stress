"""Acquisition-level representations evaluated under the shift protocols.

``mean_spectrum`` is the published ROI mean spectrum (201 QC bands); SNV is
applied inside the classifier pipeline. Every other representation is a feature
matrix built from the masked cubes by :mod:`plant_stress.features.cube` and stored as
``data/processed/features/<rep>.npz`` (``X``, ``sample_id``, ``feature_names``).
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd

from plant_stress.utils.common import FEATURES

# Display / processing order (baseline first).
REPRESENTATIONS = ["mean_spectrum", "dist_mean", "pixsnv_mean", "dist_meanstd", "dist_quantile", "dist_all", "pixsnv_all",
                   "index_dist", "probe_wbi", "probe_wbi_ndwi", "morph", "texture", "spatial", "dist_all+spatial",
                   "mean+index_dist+spatial"]

REP_LABEL = {"mean_spectrum": "ROI mean (SNV)", "dist_mean": "ROI mean (no SNV)", "pixsnv_mean": "pixel-SNV mean",
             "dist_meanstd": "mean+SD", "dist_quantile": "quantiles", "dist_all": "all distribution",
             "pixsnv_all": "all distribution (pixel-SNV)", "index_dist": "index distributions",
             "probe_wbi": "WBI probe", "probe_wbi_ndwi": "WBI+NDWI970 probe", "morph": "morphology",
             "texture": "texture", "spatial": "morphology+texture", "dist_all+spatial": "distribution+spatial",
             "mean+index_dist+spatial": "mean+indices+spatial"}

# Label-sensitivity reruns (12 disputed labels excluded): representation -> protocol subset.
LABEL_SENSITIVITY_RUNS = {"mean_spectrum": "S0,S0p,S1,S2,S2m,S3,S4,S5", "dist_all": "S0,S1,S2,S3,S5",
                          "pixsnv_all": "S0,S1,S2,S3,S5", "spatial": "S0,S1,S2,S3,S5",
                          "dist_all+spatial": "S0,S1,S2,S3,S5", "probe_wbi": "S0,S1,S2,S3,S5"}

# Permutation-validity runs: representation -> number of permutations.
PERMUTATION_RUNS = {"mean_spectrum": 500, "dist_all": 200, "pixsnv_all": 200, "spatial": 200,
                    "dist_all+spatial": 200, "morph": 200, "probe_wbi": 200}


def load_representation(rep: str, md: pd.DataFrame, X: np.ndarray) -> tuple[np.ndarray, bool]:
    """Return ``(feature matrix aligned to md rows, apply_spectral_snv)``."""
    if rep == "mean_spectrum":
        return X, True
    z = np.load(os.path.join(FEATURES, f"{rep}.npz"), allow_pickle=True)
    ids = list(z["sample_id"])
    pos = {s: i for i, s in enumerate(ids)}
    missing = [s for s in md["sample_id"] if s not in pos]
    if missing:
        raise RuntimeError(f"{rep}: {len(missing)} acquisitions lack features, e.g. {missing[:3]}")
    F = z["X"][[pos[s] for s in md["sample_id"]]].astype(np.float64)
    if not np.isfinite(F).all():
        raise RuntimeError(f"{rep}: non-finite features")
    return F, False
