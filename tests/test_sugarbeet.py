"""Extension B (E6) design logic on synthetic frames: draw order, split boundaries, preprocessing."""
import numpy as np
import pandas as pd
import pytest

from plant_stress.data import sugarbeet as sb


def _ids():
    rows = "ABCDEFGHIJKLMNOPQR"
    out = []
    for b in sb.BEDS:
        for r_i, r in enumerate(rows):
            cols = range(1, 9, 2) if r_i % 2 else range(2, 9, 2)   # checkerboard, 4 per row
            out += [f"{b}_{r}{c}" for c in cols]
    return out


def test_draw_order_reproduces_amendment_b1():
    ids = _ids()
    assert len(ids) == 216
    o = sb.draw_order(ids)
    assert o["W1"][:8] == ["P1", "F1", "F3", "H5", "Q6", "F5", "N1", "D3"]
    assert o["W2"][:8] == ["Q6", "R5", "N1", "D1", "Q8", "P7", "M4", "P5"]
    assert o["W3"][:8] == ["K2", "P7", "B5", "R1", "C4", "C2", "K4", "F7"]


def test_reflectance_flat_field():
    raw = np.full((3, 2, 2), 128, np.uint8)
    meta = {"input_scale": 255.0, "reference_spectrum": [0.25, 0.25, 0.25], "reference_multiplier": 2.0}
    C = sb.reflectance(raw, meta, np.zeros(3, np.float32))
    assert np.allclose(C, (128 / 255) / 0.5)


@pytest.fixture
def frame(monkeypatch):
    from plant_stress.evaluation import sugarbeet as ev

    plants = [f"W1_a{i}" for i in range(8)] + [f"W2_b{i}" for i in range(8)] + [f"W3_c{i}" for i in range(8)]
    monkeypatch.setattr(ev, "selected_plants", lambda: plants)
    days = [f"2025_09_{d:02d}" for d in range(4, 15)]
    D = pd.DataFrame([(p, d) for p in plants for d in days], columns=["plant_id", "date"])
    D["bed"] = D.plant_id.str[:2]
    D["y"] = (D.bed != "W1").astype(int)
    return ev, D


def test_plant_folds_and_joint_holdout_are_disjoint(frame):
    ev, D = frame
    for tr, te in ev._plant_folds(D):
        assert not set(D.plant_id.iloc[tr]) & set(D.plant_id.iloc[te])
    seen = []
    for tr, te in ev._joint(D):
        if len(te) == 0:
            continue
        assert not set(D.plant_id.iloc[tr]) & set(D.plant_id.iloc[te])
        assert not set(D.date.iloc[tr]) & set(D.date.iloc[te])
        seen += list(te)
    assert sorted(seen) == list(range(len(D)))


def test_bed_heldout_and_forward(frame):
    ev, D = frame
    f = ev._bed_heldout(D)
    te = np.concatenate([t for _, t in f])
    assert sorted(te) == list(range(len(D)))
    for tr, t in f:
        assert set(D.bed.iloc[tr]) & {"W2", "W3"} and not ({"W2", "W3"} & set(D.bed.iloc[tr]) & set(D.bed.iloc[t]))
        assert not set(D.plant_id.iloc[tr]) & set(D.plant_id.iloc[t])
    for tr, t in ev._forward(D):
        assert D.date.iloc[tr].max() < D.date.iloc[t].min()
        assert D.date.iloc[t].min() >= ev.FWD_FIRST_TEST
