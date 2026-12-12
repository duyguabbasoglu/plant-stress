"""Guards for extension E4 (maize). Synthetic split tests always run."""

from __future__ import annotations

import numpy as np
import pandas as pd

from plant_stress.evaluation.maize_vib import check_split, enumerate_splits


def _meta(seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for g in ("A", "B", "C"):
        for t in ("control", "drought"):
            for p in range(6):
                pot = f"{g}{t[0]}{p}"
                for w in sorted(rng.choice(np.arange(14, 20), 3, replace=False)):
                    rows.append({"pot": pot, "genotype": g, "treatment": t, "week_block": int(w), "date": int(w)})
    m = pd.DataFrame(rows)
    m["sample_id"] = m.pot + "|" + m.date.astype(str)
    return m


def test_every_protocol_predicts_each_row_once_without_leakage():
    m = _meta()
    cover = {}
    for prot, _, tr, te, inner, ig in enumerate_splits(m):
        check_split(m, prot, tr, te)
        cover.setdefault(prot, []).extend(te.tolist())
        if prot == "M-WP":
            assert not set(m.pot[tr]) & set(m.pot[te]) and not set(m.week_block[tr]) & set(m.week_block[te])
        if prot == "M-W":
            assert set(m.pot[tr]) & set(m.pot[te])  # same pots, other weeks, stay in training
    for prot, idx in cover.items():
        assert sorted(idx) == list(range(len(m))), prot


def test_check_split_detects_pot_leakage():
    m = _meta()
    te = np.array([0])                                   # one row of the first pot
    tr = np.flatnonzero((m.pot == m.pot[0]) & (m.index != 0))  # other rows of the same pot
    try:
        check_split(m, "M-P", tr, te)
    except AssertionError:
        return
    raise AssertionError("pot leakage not detected")
