"""Guards for extension E1 (potato physiology). Skipped if the potato data are absent."""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

from plant_stress.utils.common import POTATO_RAW

pytestmark = pytest.mark.skipif(not os.path.exists(os.path.join(POTATO_RAW, "measurements.xlsx")),
                                reason="potato dataset not downloaded")


@pytest.fixture(scope="module")
def e1():
    import plant_stress.evaluation.potato_physiology as m

    J, X = m.joined("vnir")
    return m, J, X


def test_physiology_is_same_session_and_row_aligned(e1):
    m, J, X = e1
    raw = pd.read_excel(os.path.join(POTATO_RAW, "measurements.xlsx")).set_index("Pot")
    col = {1: "gsw_DAI_10", 2: "gsw_DAI_40", 3: "gsw_DAI_70"}
    for _, r in J.sample(25, random_state=0).iterrows():
        assert np.isclose(r.gsw, raw.loc[r.plant_id, col[r.session]])
    assert X.shape[0] == len(J) == 210
    # only the documented deviation D1 rows are clipped
    P = m.load_physiology()
    assert int(P.gsw_clipped.sum()) == 2


def test_outer_splits_are_leak_free(e1):
    m, J, X = e1
    plants, sess = J.plant_id.to_numpy(), J.session.to_numpy()
    for p, sid, tr, te, inner in m.outer_splits(J):
        assert not set(J.sample_id[tr]) & set(J.sample_id[te])
        if p in ("P1", "P4"):
            assert not set(plants[tr]) & set(plants[te])
        if p in ("P2", "P4"):
            assert not set(sess[tr]) & set(sess[te])


def test_within_cell_permutation_preserves_cell_balance(e1):
    m, J, X = e1
    d = J[J.session == 1]
    # a trait equal to the label indicator must give the minimum attainable p-value
    v = (d.water_binary == "WD").astype(float).to_numpy()
    p = m.perm_within_cells(v, d.water_binary.to_numpy(), d.nem_cell.to_numpy(), 199, 0)
    assert p == pytest.approx(1 / 200)
    # a trait constant within cells carries no label information
    c = pd.factorize(d.nem_cell)[0].astype(float)
    assert m.perm_within_cells(c, d.water_binary.to_numpy(), d.nem_cell.to_numpy(), 199, 0) == 1.0


def test_holm_is_monotone_and_bounded():
    from plant_stress.evaluation.potato_physiology import holm

    adj = holm([0.01, 0.04, 0.03, 0.5])
    assert np.all(adj <= 1) and np.all(adj >= [0.01, 0.04, 0.03, 0.5])
    assert adj[0] == pytest.approx(0.04)
