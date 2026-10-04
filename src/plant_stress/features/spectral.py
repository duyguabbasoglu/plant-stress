"""Feature construction from ROI mean spectra.

The modelling unit throughout this project is **one acquisition** (one
hyperspectral image of one plant on one date), represented by the mean
reflectance of its ROI pixels. This deliberately avoids pixel-level
pseudo-replication: the tens of thousands of pixels inside a single plant's ROI
are not independent biological samples, and treating them as such inflates
apparent sample size by ~4 orders of magnitude.
"""

from __future__ import annotations

import numpy as np


def nearest_band(wavelengths: np.ndarray, target_nm: float) -> int:
    """Index of the band whose centre is closest to ``target_nm``."""
    return int(np.argmin(np.abs(np.asarray(wavelengths) - target_nm)))


def vegetation_indices(X: np.ndarray, wavelengths: np.ndarray) -> dict[str, np.ndarray]:
    """Compute classical VNIR vegetation indices from mean spectra.

    Definitions follow the dataset's own MATLAB code where applicable (NDVI with
    800/660 nm, PRI with 531/570 nm) so that our values are comparable with the
    published ``summary_metrics`` files, plus a few standard additions.
    """
    X = np.asarray(X, dtype=np.float64)
    w = np.asarray(wavelengths, dtype=np.float64)

    def R(nm: float) -> np.ndarray:
        return X[:, nearest_band(w, nm)]

    def nd(a: float, b: float) -> np.ndarray:
        ra, rb = R(a), R(b)
        den = ra + rb
        den = np.where(np.abs(den) < 1e-12, 1e-12, den)
        return (ra - rb) / den

    out = {
        "NDVI": nd(800, 660),
        "RedEdgeNDVI": nd(800, 720),
        "PRI": nd(531, 570),
        "BandRatio_700_670": R(700) / np.where(np.abs(R(670)) < 1e-12, 1e-12, R(670)),
        "GNDVI": nd(800, 550),
        "MCARI_like": ((R(700) - R(670)) - 0.2 * (R(700) - R(550)))
        * (R(700) / np.where(np.abs(R(670)) < 1e-12, 1e-12, R(670))),
        "NDWI_like": nd(860, 970),
        "CI_green": R(780) / np.where(np.abs(R(550)) < 1e-12, 1e-12, R(550)) - 1.0,
    }
    # Red-edge inflection point: wavelength of maximum first derivative in the
    # 680-760 nm window, a classical stress-sensitive descriptor.
    lo, hi = nearest_band(w, 680), nearest_band(w, 760)
    d1 = np.gradient(X, w, axis=1)
    seg = d1[:, lo : hi + 1]
    out["REIP_nm"] = w[lo + np.argmax(seg, axis=1)]
    return out


def spectral_entropy(X: np.ndarray) -> np.ndarray:
    """Shannon entropy of the sum-normalised spectrum, as in the dataset's MATLAB.

    Note this is computed here on the *mean* ROI spectrum, whereas the published
    ``SpectralEntropy`` column averages per-pixel entropies. The two are not
    identical (Jensen's inequality); we therefore keep them as distinct columns
    and never silently interchange them.
    """
    X = np.asarray(X, dtype=np.float64)
    P = X / np.where(np.abs(X.sum(axis=1, keepdims=True)) < 1e-12, 1e-12, X.sum(axis=1, keepdims=True))
    P = np.clip(P, np.finfo(float).eps, None)
    return -np.sum(P * np.log2(P), axis=1)


def summary_statistics(X: np.ndarray) -> dict[str, np.ndarray]:
    """Cheap global descriptors of spectrum shape (not wavelength-specific)."""
    X = np.asarray(X, dtype=np.float64)
    return {
        "mean_reflectance": X.mean(axis=1),
        "std_reflectance": X.std(axis=1),
        "max_reflectance": X.max(axis=1),
        "spectral_entropy_meanspec": spectral_entropy(X),
    }
