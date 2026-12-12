"""Guards for extension E3 (lettuce). Synthetic tests always run; data tests are skipped unless the
supplement has been fetched."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from plant_stress.data.lettuce import FILES, RAW
from plant_stress.evaluation.lettuce import MetabolitePrep, outer_splits


def _meta():
    rows = []
    for e in (7, 8, 9):
        for d in (5, 14):
            for t in ("Control", "Drought"):
                for p in range(1, 6):
                    rows.append({"sample_id": f"D{e}_DAT{d}_{t}_P{p}", "exp": e, "dat": d, "treatment": t})
    m = pd.DataFrame(rows)
    m["strat"] = m.exp.astype(str) + "_" + m.dat.astype(str) + "_" + m.treatment
    return m


def test_metabolite_prep_uses_training_rows_only():
    rng = np.random.default_rng(0)
    tr = rng.uniform(1, 10, (20, 4))
    tr[:6, 1] = np.nan          # 30 % missing in training -> dropped
    tr[0, 2] = np.nan           # 5 % missing -> kept, imputed
    te = rng.uniform(1, 10, (5, 4))
    te[:, 0] = np.nan           # all missing in test rows must not affect the fit
    te[0, 0] = 1e-6             # an extreme test value must not change the training minimum
    p = MetabolitePrep(0.2).fit(tr)
    assert p.keep_.tolist() == [True, False, True, True]
    assert np.isclose(p.fill_[0], np.log2(np.nanmin(tr[:, 0]) / 2))
    out = p.transform(te)
    assert out.shape == (5, 3) and np.isfinite(out).all()
    assert np.allclose(out[1:, 0], p.fill_[0])


def test_outer_splits_have_no_experiment_or_sample_leakage():
    m = _meta()
    seen = {"L-R": 0, "L-W": 0, "L-E": 0}
    for prot, _, tr, te, _ in outer_splits(m):
        seen[prot] += 1
        assert not set(m.sample_id.iloc[tr]) & set(m.sample_id.iloc[te])
        if prot == "L-E":
            assert not set(m.exp.iloc[tr]) & set(m.exp.iloc[te])
        if prot == "L-W":
            assert m.exp.iloc[te].nunique() == 1 and set(m.exp.iloc[tr]) == set(m.exp.iloc[te])
    assert seen == {"L-R": 5, "L-W": 9, "L-E": 3}


@pytest.mark.skipif(not all((RAW / f).exists() for f in FILES), reason="lettuce supplement not fetched")
def test_loader_label_coding_and_counts():
    from plant_stress.data.lettuce import load_lettuce

    meta, mods, wl = load_lettuce()
    assert len(meta) == 156 and meta.has_omics.sum() == 129 and len(wl) == 172
    assert ((meta.dat > 0) & meta.has_omics).sum() == 102
    assert all(len(v) == len(meta) for v in mods.values())
    assert meta.sample_id.is_unique
