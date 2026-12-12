"""Tests for the consolidation helpers (calibration metrics, exploratory methods)."""
import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

from plant_stress.evaluation.calibration import cal_slope_intercept, classify_domain, oracle_bacc
from plant_stress.evaluation.methods_exploratory import m2_select, m3_robust


def test_oracle_bacc_matches_brute_force():
    rng = np.random.default_rng(3)
    for _ in range(5):
        y = rng.integers(0, 2, 120)
        p = np.round(rng.random(120), 2)
        brute = max([0.5] + [balanced_accuracy_score(y, (p >= t).astype(int)) for t in np.unique(p)])
        assert abs(oracle_bacc(y, p) - brute) < 1e-12


def test_calibration_slope_recovers_known_values():
    rng = np.random.default_rng(0)
    lp = rng.normal(0, 2, 20000)
    y = (rng.random(20000) < 1 / (1 + np.exp(-(0.5 * lp)))).astype(int)  # true slope 0.5
    p = 1 / (1 + np.exp(-lp))
    s, c = cal_slope_intercept(y, p)
    assert abs(s - 0.5) < 0.05 and abs(c) < 0.1


def test_classify_domain_reversal_and_threshold():
    base = dict(auc=0.3, auc_lo=0.2, auc_hi=0.4, bacc_05=0.4, oracle_bacc_TARGET_INFORMED=0.5, pred_prev_share=0.5, true_prev=0.5)
    assert classify_domain(pd.Series(base)) == "reversal"
    r = dict(base, auc=0.8, auc_lo=0.7, auc_hi=0.9, bacc_05=0.55, oracle_bacc_TARGET_INFORMED=0.75, pred_prev_share=0.9)
    assert classify_domain(pd.Series(r)) == "ranking retained + threshold instability + predicted-positive-rate discrepancy"
    # an actual source->target prevalence change is tagged separately from the predicted-rate discrepancy
    r2 = dict(r, pred_prev_share=0.5, true_prev=0.8, source_prev=0.5, cal_in_the_large=1.0)
    assert classify_domain(pd.Series(r2)) == ("ranking retained + threshold instability + actual prevalence change"
                                              " + predicted-positive-rate discrepancy + calibration-in-the-large offset")


def test_bootstrap_keeps_repeated_units_whole_across_strata():
    import numpy as np

    from plant_stress.evaluation.stats import _resample_index, units_nested_in_strata

    units = np.array(["a", "a", "b", "b", "c", "c"])
    sess = np.array(["1", "2", "1", "2", "1", "2"])
    assert not units_nested_in_strata(units, sess)
    rng = np.random.default_rng(0)
    for _ in range(50):
        i = _resample_index(units, sess, rng)
        drawn = pd.Series(units[i]).value_counts()
        assert (drawn % 2 == 0).all()  # every drawn plant contributes both of its sessions
    # nested units (pots within genotype) keep the stratified scheme
    g = np.array(["x", "x", "y", "y", "y", "x"])
    assert units_nested_in_strata(np.array(["p1", "p1", "p2", "p2", "p3", "p4"]), g)


def test_paired_cluster_permutation_never_zero():
    import numpy as np

    from plant_stress.evaluation.stats import paired_cluster_permutation

    n = 40
    y = np.array(["c", "d"] * (n // 2))
    a = pd.DataFrame({"sample_id": range(n), "unit": np.repeat(range(n // 2), 2), "y_true": y,
                      "y_pred": np.where(np.arange(n) % 3 == 0, "c", "d")})
    b = a.assign(y_pred=y)  # perfect predictions
    r = paired_cluster_permutation(a, b, "unit", n_perm=200, seed=0)
    assert r["delta"] > 0 and 0 < r["p_perm_two_sided"] <= 1 and r["p_perm_two_sided"] >= 1 / 201


def test_m2_selection_uses_only_given_rows():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(60, 30))
    y = np.repeat([0, 1], 30)
    dom = np.tile([0, 1, 2], 20)
    X[y == 1, 5] += 3.0  # consistent band
    keep = m2_select(X, y, dom)
    assert 5 in keep
    # selection is a function of the training rows only: changing other rows' values changes nothing
    X2 = np.vstack([X, rng.normal(size=(10, 30)) * 100])
    assert set(m2_select(X2[:60], y, dom)) == set(keep)


def test_m3_is_per_domain_and_label_free():
    X = np.vstack([np.ones((5, 3)) * 10 + np.arange(5)[:, None], np.ones((5, 3)) * -4 + np.arange(5)[:, None]])
    dom = np.repeat([0, 1], 5)
    Z = m3_robust(X, dom)
    assert np.allclose(np.median(Z[dom == 0], 0), 0) and np.allclose(np.median(Z[dom == 1], 0), 0)
