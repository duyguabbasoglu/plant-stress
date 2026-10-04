"""Data-layer guarantees: the free-text label decoder refuses to guess, band quality control
removes exactly the defective detector columns, and the cached dataset loads row-aligned with
its band mask applied."""

from __future__ import annotations

import numpy as np
import pytest

from plant_stress.data.loader import band_quality, load_dataset, normalise_description
from plant_stress.utils.common import PROCESSED

pytestmark_processed = pytest.mark.skipif(
    not (PROCESSED / "metadata.csv").exists(), reason="data/processed not built"
)


@pytest.mark.parametrize(
    "raw,species,treatment",
    [
        ("SAS", "annual_sowthistle", "standard"),
        ("ASTDrought", "annual_sowthistle", "drought"),
        ("LMNF", "little_mallow", "lowfert"),
        ("OverwateredAS", "annual_sowthistle", "overwater"),
        ("OWM", "little_mallow", "overwater"),
    ],
)
def test_description_decoder_recovers_known_codes(raw, species, treatment):
    _, sp, tr = normalise_description(raw)
    assert (sp, tr) == (species, treatment)


@pytest.mark.parametrize("raw", [None, "", "NFSTD", "xyzzy"])
def test_description_decoder_declines_to_guess(raw):
    """An undecodable or self-contradictory code must surface as missing, never as a guess."""
    _, sp, tr = normalise_description(raw)
    assert sp is None and tr is None


def _toy_spectra(n=40, n_bands=24, seed=0):
    rng = np.random.default_rng(seed)
    wl = np.linspace(400.0, 1000.0, n_bands)
    base = 0.1 + 0.4 / (1 + np.exp(-(wl - 720) / 25))
    X = base + rng.normal(0, 0.002, (n, n_bands)) + rng.normal(0, 0.01, (n, 1))
    return X, wl


def test_band_quality_flags_an_uncorrelated_detector_column():
    X, wl = _toy_spectra()
    X[:, -1] = np.random.default_rng(1).normal(0.05, 0.02, len(X))  # truncated final column
    keep, diag = band_quality(X, wl)
    assert not keep[-1], "an uncorrelated final band must be dropped"
    assert keep[: len(keep) - 1].all(), "no healthy band may be dropped"
    assert len(diag) == X.shape[1] and diag["keep"].tolist() == keep.tolist()


def test_band_quality_keeps_every_band_of_a_clean_spectrum():
    X, wl = _toy_spectra()
    keep, _ = band_quality(X, wl)
    assert keep.all()


@pytestmark_processed
def test_cached_dataset_is_row_aligned_and_band_masked():
    md, X, wl = load_dataset()
    assert len(md) == X.shape[0]
    assert X.shape[1] == len(wl)
    md_full, X_full, wl_full = load_dataset(apply_band_mask=False)
    assert X_full.shape[1] == len(wl_full) >= X.shape[1]
    assert len(md_full) == len(md)
    assert np.isfinite(X).all()
    # the mask only ever removes bands, never reorders or rescales the survivors
    assert set(np.round(wl, 4)).issubset(set(np.round(wl_full, 4)))


@pytestmark_processed
def test_cached_metadata_carries_the_grouping_keys_the_protocols_need():
    md, _, _ = load_dataset()
    for col in ("sample_id", "species", "treatment", "session_date", "putative_plant_id", "stress_binary"):
        assert col in md.columns, col
    assert md.sample_id.is_unique
    assert md.session_date.notna().all()
    # a putative plant never spans two species or treatments
    assert (md.groupby("putative_plant_id")[["species", "treatment"]].nunique() == 1).all().all()
