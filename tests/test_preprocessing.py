"""Preprocessing and classifier guarantees: SNV is stateless, PLS-DA round-trips, and the
shared configuration holds the values the protocols assume."""

from __future__ import annotations

import numpy as np

from plant_stress.evaluation.protocols import SHARED_DATES
from plant_stress.features.preprocessing import SNV
from plant_stress.models.classical import PLSDA
from plant_stress.utils.common import SEED


def _toy(n_per_class=12, n_bands=40, seed=0):
    rng = np.random.default_rng(seed)
    X, y = [], []
    for ci, c in enumerate(["a", "b", "c"]):
        for i in range(n_per_class):
            X.append(np.linspace(0.1, 0.6, n_bands) + 0.05 * ci + 0.02 * (i % 6) + rng.normal(0, 0.01, n_bands))
            y.append(c)
    return np.array(X), np.array(y)


def test_snv_is_row_wise_and_stateless():
    X, _ = _toy()
    full = SNV().fit_transform(X)
    subset = SNV().fit(X[:5]).transform(X[:5])
    assert np.allclose(full[:5], subset), "SNV depends on other rows"


def test_plsda_round_trip():
    X, y = _toy()
    m = PLSDA(n_components=4).fit(X, y)
    proba = m.predict_proba(X)
    assert m.predict(X).shape == y.shape
    assert proba.shape == (len(y), 3) and np.allclose(proba.sum(axis=1), 1.0)
    assert (m.predict(X) == y).mean() > 0.5


def test_config_values():
    assert SEED == 20260914
    assert SHARED_DATES == ("2025-01-24", "2025-02-05")
