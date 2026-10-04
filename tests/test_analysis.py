"""Analysis helpers: the variance partition is an exact sum-of-squares decomposition, the
restricted permutation keeps blocks intact, and the collapse statistic detects degenerate
predictions."""

from __future__ import annotations

import numpy as np
import pandas as pd

from plant_stress.analysis.error_analysis import collapse_stats
from plant_stress.analysis.variance_partition import permute_within, split_plot, ss_total, two_way


def test_two_way_partition_is_exact_and_attributes_a_pure_session_effect():
    rng = np.random.default_rng(0)
    sess = np.repeat(np.arange(4), 30)
    trt = np.tile(np.repeat(np.arange(5), 6), 4)
    Y = sess[:, None] * np.ones((1, 10)) + rng.normal(0, 0.01, (120, 10))
    d = two_way(Y, sess, trt)
    assert np.isclose(sum(v.sum() for v in d.values()), ss_total(Y).sum())
    tot = ss_total(Y).sum()
    assert d["A"].sum() / tot > 0.99 and d["B"].sum() / tot < 0.01


def test_split_plot_partition_sums_to_total():
    rng = np.random.default_rng(1)
    plants = np.repeat(np.arange(20), 3)
    session = np.tile(np.arange(3), 20)
    water = np.repeat(np.array(["WW", "WD"] * 10), 3)
    nem = np.repeat(np.repeat(np.arange(5), 4), 3)
    Y = rng.normal(size=(60, 8))
    d = split_plot(Y, plants, session, water, nem)
    main = ["treatment", "plant within treatment", "session", "session x treatment", "residual"]
    assert np.isclose(sum(d[k].sum() for k in main), ss_total(Y).sum())
    assert np.isclose(d["water"].sum() + d["nematode"].sum() + d["water x nematode"].sum(), d["treatment"].sum())


def test_permute_within_preserves_block_contents():
    labels = np.array(list("aabbccaabbcc"))
    blocks = np.repeat([0, 1], 6)
    out = permute_within(labels, blocks, np.random.default_rng(0))
    for b in (0, 1):
        assert sorted(out[blocks == b]) == sorted(labels[blocks == b])


def test_collapse_stats_detects_single_class_predictions():
    s = collapse_stats(pd.Series(["x"] * 9 + ["y"]))
    assert s == {"n_pred_classes": 2, "dominant_pred_class": "x", "dominant_pred_share": 0.9}
