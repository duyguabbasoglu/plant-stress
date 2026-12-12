"""Guards for extension E2 (2021 potato). Split tests use a synthetic design and always run;
manifest tests are skipped unless the archive listing has been fetched."""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

from plant_stress.data.potato2021 import RAW2021, select_tiles
from plant_stress.evaluation.potato2021 import check_split, enumerate_splits


def _design(n_kk=(15, 14), n_ks=(9, 9), sessions=5):
    rows = []
    for cult, (nk, ns) in (("KK", n_kk), ("KS", n_ks)):
        for trt, n in (("K", nk), ("S", ns)):
            for i in range(n):
                for s in range(1, sessions + 1):
                    lab = f"{cult}-{trt}-{i:02d}"
                    rows.append({"plant_id": lab, "label": lab, "session": s, "cultivar": cult, "treatment": trt,
                                 "water": "control" if trt == "K" else "drought"})
    md = pd.DataFrame(rows)
    md["sample_id"] = md.label + "|S" + md.session.astype(str)
    md["strat"] = md.cultivar + "_" + md.treatment
    return md


def test_every_split_respects_its_grouping():
    md = _design()
    seen = {}
    for protocol, sid, tr, te, inner in enumerate_splits(md, 0):
        check_split(md, protocol, tr, te)  # raises on leakage
        seen.setdefault(protocol, []).extend(te.tolist())
    # Q0, Q0w, Q1, Q2, Q4 each test every observation exactly once
    for p in ("Q0", "Q0w", "Q1", "Q2", "Q4"):
        assert sorted(seen[p]) == list(range(len(md))), p
    assert set(md.cultivar[seen["C1"]]) == {"KK", "KS"}


def test_check_split_catches_leakage():
    md = _design()
    tr = np.flatnonzero(md.session != 1)
    te = np.flatnonzero(md.session == 1)
    with pytest.raises(AssertionError):
        check_split(md, "Q1", tr, te)  # plants recur -> must fail the plant guard
    with pytest.raises(AssertionError):
        check_split(md, "Q2", np.arange(len(md)), te)  # test rows in training


def test_tile_selection_is_deterministic_and_spread():
    T = pd.DataFrame({"session": 1, "label": "KK-K-01", "slice": np.arange(40)[::-1]})
    S = select_tiles(T, k=4)
    assert sorted(S.slice) == [0, 13, 26, 39]
    assert select_tiles(T.iloc[:3], k=4).shape[0] == 3


@pytest.mark.skipif(not os.path.exists(RAW2021 / "central_directories.json"), reason="archive listing not fetched")
def test_manifest_matches_article_counts():
    from plant_stress.data.potato2021 import build_manifest

    T = build_manifest()
    assert len(T) == 9718
    c = T.groupby(["cultivar", "treatment"]).size().to_dict()
    assert c == {("KK", "K"): 3217, ("KK", "S"): 2772, ("KS", "K"): 1742, ("KS", "S"): 1987}  # article section 2.4
    assert T.label.nunique() == 51
    assert T[T.in_all_sessions].label.nunique() == 47
