"""Spectral preprocessing used by the canonical pipeline.

SNV (Standard Normal Variate) is the only spectral preprocessing in the final
study. It is stateless (each spectrum is normalised by its own mean and standard
deviation across bands), so it cannot leak information between rows, and it is
still placed inside the classifier :class:`~sklearn.pipeline.Pipeline` for
uniformity.

An earlier benchmark of alternative preprocessing (MSC, Savitzky-Golay smoothing
and derivatives, L2 normalisation, detrending and their combinations) found no
combination that beat SNV under a held-out-session protocol, so SNV is the only
spectral preprocessing retained here.
"""

from __future__ import annotations

import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.utils.validation import check_array


class SNV(BaseEstimator, TransformerMixin):
    """Standard Normal Variate: z-score each spectrum along the wavelength axis.

    Removes multiplicative scatter and additive baseline effects that arise from
    differing plant-to-camera distance and canopy geometry. Stateless: the
    transform depends only on the spectrum itself, so it cannot leak.
    """

    def fit(self, X, y=None):
        check_array(X)
        return self

    def transform(self, X):
        X = check_array(X, dtype=np.float64)
        mu = X.mean(axis=1, keepdims=True)
        sd = X.std(axis=1, keepdims=True)
        sd[sd == 0] = 1.0
        return (X - mu) / sd
