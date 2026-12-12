"""E6 post-review: reference IDs, dependency components and reference-aware splits (synthetic)."""
import numpy as np
import pandas as pd
import pytest

from plant_stress.evaluation import sugarbeet as sb
from plant_stress.evaluation import sugarbeet_refaware as ra
from plant_stress.evaluation.sugarbeet_reference import reference_id


def _frame():
    """3 beds x 6 rows x 2 plants x 4 days; plants in one row share one reference per day."""
    rows = []
    for b in ("W1", "W2", "W3"):
        for r in "ABCDEF":
            for c in (1, 2):
                for d in range(4):
                    rows.append({"plant_id": f"{b}_{r}{c}", "bed": b, "row": r, "bed_row": f"{b}_{r}",
                                 "date": f"2025_09_0{d + 1}", "y": int(b != "W1"),
                                 "reference_id": f"{b}{r}{d}"})
    D = pd.DataFrame(rows)
    D["sample_id"] = D.plant_id + "|" + D.date
    return D


def test_reference_id_is_stable_and_content_based():
    m = {"reference_spectrum": [32.0, 35.0, 255.0], "reference_multiplier": 2.0}
    assert reference_id(m) == reference_id(dict(m))
    assert reference_id(m) != reference_id({**m, "reference_spectrum": [32.0, 35.0, 254.0]})
    assert reference_id(m) != reference_id({**m, "reference_multiplier": 1.0})
    assert len(reference_id(m)) == 64


def test_components_join_same_plant_and_same_reference():
    D = _frame()
    comp = ra.components(D)
    # each bed row is one component (shared plants over days + shared references within a day)
    assert len(np.unique(comp)) == 18
    assert (D.groupby("bed_row").apply(lambda g: comp[g.index].tolist().count(comp[g.index[0]]) == len(g))).all()


def test_plant_grouped_folds_leak_references_but_reference_aware_folds_do_not():
    D = _frame()
    P = ra._sgkf(D, D.plant_id)
    rid = D.reference_id.to_numpy()
    assert any(set(rid[tr]) & set(rid[te]) for tr, te in P), "synthetic design must exhibit the leak"
    with pytest.raises(AssertionError):
        ra.check_splits(D, P, "RG pretend-reference-aware")
    for name, sp in ra.boundaries(D).items():
        chk = ra.check_splits(D, sp, name)      # raises on overlap for every non-original boundary
        assert chk["coverage"] == 1.0 and chk["all_training_folds_two_classes"]


def test_joint_row_day_boundary_excludes_test_rows_and_day():
    D = _frame()
    for tr, te in ra.boundaries(D)["RD unseen row + unseen day"]:
        assert not set(D.bed_row.iloc[tr]) & set(D.bed_row.iloc[te])
        assert not set(D.date.iloc[tr]) & set(D.date.iloc[te])


def test_fit_predict_refuses_single_class_training_fold():
    y = np.array([0, 0, 1, 1])
    X = np.arange(8, dtype=float).reshape(4, 2)
    with pytest.raises(ValueError):
        sb._fit_predict(X, y, [(np.array([0, 1]), np.array([2, 3]))])


def test_otsu_separates_bimodal_values():
    rng = np.random.default_rng(0)
    v = np.concatenate([rng.normal(0.0, 0.05, 500), rng.normal(0.6, 0.05, 500)])
    t = ra.otsu_threshold(v)
    assert 0.15 < t < 0.45
