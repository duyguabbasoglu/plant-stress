"""Shift-protocol guards: split disjointness, date exclusion, source-only selection, paired statistics."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from plant_stress.evaluation.protocols import (
    SHARED_DATES,
    assert_date_excluded,
    assert_disjoint,
    check_split,
    enumerate_splits,
    run_split,
)
from plant_stress.evaluation.stats import boot_ci, paired_boot_diff

AS_DATES = ["2025-01-06", "2025-01-09", "2025-01-15", "2025-01-24", "2025-02-05"]
LM_DATES = ["2025-01-24", "2025-02-05", "2025-03-03"]
TREAT = ["standard", "drought", "overwater", "highfert", "lowfert"]


def toy_md(n_rep=3, seed=0):
    rng = np.random.default_rng(seed)
    rows, X = [], []
    for sp, dates in [("annual_sowthistle", AS_DATES), ("little_mallow", LM_DATES)]:
        for d in dates:
            for ti, t in enumerate(TREAT):
                for r in range(n_rep):
                    rows.append(dict(species=sp, treatment=t, session_date=d,
                                     sample_id=f"{sp}|{t}|{d}|{r}", putative_plant_id=f"{sp}|{t}|p{r}",
                                     stress_binary="control" if t == "standard" else "stressed"))
                    X.append(np.linspace(0.1, 0.6, 30) + 0.03 * ti + rng.normal(0, 0.01, 30))
    return pd.DataFrame(rows), np.array(X)


def test_guard_helpers_raise():
    with pytest.raises(AssertionError, match="ACQUISITION LEAKAGE"):
        assert_disjoint(["a", "b"], ["b"])
    with pytest.raises(AssertionError, match="DATE LEAKAGE"):
        assert_date_excluded(["2025-01-24", "2025-01-06"], "2025-01-24")


def test_all_enumerated_splits_are_clean():
    md, _ = toy_md()
    splits = enumerate_splits(md, seed=0)
    assert {s.protocol for s in splits} == {"S0", "S0p", "S1", "S2", "S2m", "S3", "S4", "S5"}
    for s in splits:
        check_split(md, s)


def test_s3_removes_shared_date_from_source_and_s2_keeps_it():
    md, _ = toy_md()
    date = md.session_date.to_numpy()
    for s in enumerate_splits(md, seed=0, protocols=("S2", "S3")):
        assert s.target_date in SHARED_DATES
        assert set(date[s.te]) == {s.target_date}
        if s.protocol == "S3":
            assert s.target_date not in set(date[s.tr])
        else:
            assert s.target_date in set(date[s.tr])


def test_s2m_matches_s3_source_size():
    md, _ = toy_md()
    sp = enumerate_splits(md, seed=0, protocols=("S2m", "S3"))
    s3 = {(s.source, s.target_date): len(s.tr) for s in sp if s.protocol == "S3"}
    for s in sp:
        if s.protocol == "S2m":
            assert len(s.tr) == s3[(s.source, s.target_date)]
            assert s.target_date in set(md.session_date.to_numpy()[s.tr])


def test_cross_species_test_rows_never_in_training():
    md, _ = toy_md()
    sp = md.species.to_numpy()
    for s in enumerate_splits(md, seed=0, protocols=("S2", "S2m", "S3", "S5")):
        assert set(sp[s.tr]) == {s.source} and set(sp[s.te]) == {s.target} and s.source != s.target


def test_selection_ignores_test_labels_and_spectra():
    """No target-domain fitting: corrupting test labels AND test spectra must not
    change which configuration is selected, nor the fitted decision rule."""
    md, X = toy_md()
    y = md.treatment.to_numpy()
    sessions = md.session_date.to_numpy()
    s = [s for s in enumerate_splits(md, 0, ("S3",))][0]
    r1 = run_split(X, y, sessions, s.tr, s.te, True, 0, n_jobs=1)
    y2, X2 = y.copy(), X.copy()
    y2[s.te] = np.random.default_rng(1).permutation(y2[s.te])
    X2[s.te] += np.random.default_rng(2).normal(0, 1.0, X2[s.te].shape)
    r2 = run_split(X2, y2, sessions, s.tr, s.te, True, 0, n_jobs=1)
    assert r1.selected == r2.selected
    assert r1.inner_scores == r2.inner_scores
    r3 = run_split(X, y2, sessions, s.tr, s.te, True, 0, n_jobs=1)
    assert np.array_equal(r1.pred_selected, r3.pred_selected)


def test_paired_bootstrap_requires_identical_rows():
    a = pd.DataFrame({"sample_id": ["a", "b", "c", "d"], "y_true": [0, 1, 0, 1], "y_pred": [0, 1, 1, 1], "session_date": ["x"] * 4})
    b = a.copy(); b["y_pred"] = [0, 1, 0, 1]
    r = paired_boot_diff(a, b, unit="sample_id", n_boot=200)
    assert r["delta"] > 0
    with pytest.raises(ValueError):
        paired_boot_diff(a, b.iloc[:3], unit="sample_id")


def test_session_bootstrap_collapses_with_one_session():
    df = pd.DataFrame({"y_true": [0, 1] * 10, "y_pred": [0, 1] * 10, "session_date": ["s"] * 20})
    ci = boot_ci(df, unit="session_date", n_boot=100)
    assert ci["lo"] == ci["hi"] == 1.0
