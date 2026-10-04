"""External potato guards: true plant grouping is really used, and protocols exclude what they
claim to exclude. Skipped if the dataset is not downloaded."""

from __future__ import annotations

import os

import numpy as np
import pytest

from plant_stress.utils.common import POTATO_RAW

pytestmark = pytest.mark.skipif(not os.path.exists(os.path.join(POTATO_RAW, "measurements.xlsx")),
                                reason="potato dataset not downloaded")


@pytest.fixture(scope="module")
def pot():
    import plant_stress.evaluation.potato as mod

    md, X, bands, audit = mod.load_potato("vnir")
    return mod, md, X, audit


def test_real_plant_ids_and_design(pot):
    mod, md, X, audit = pot
    assert len(md) == 210 and X.shape[0] == 210
    assert md.plant_id.nunique() == 70
    assert (md.groupby("plant_id").session.nunique() == 3).all(), "every plant must appear in all 3 sessions"
    assert (md.groupby("plant_id").treatment10.nunique() == 1).all(), "treatment must be constant per plant"
    assert (md.drop_duplicates("plant_id").treatment10.value_counts() == 7).all()
    ct = md.drop_duplicates("plant_id").groupby(["Watering", "Nematode", "Inoculum"]).size()
    assert (ct == 7).all(), "water x nematode design must be fully crossed"


def test_plant_grouped_protocols_have_no_plant_overlap(pot):
    mod, md, X, audit = pot
    plants = md.plant_id.to_numpy()
    seen = set()
    for protocol, sid, tr, te, inner in mod.enumerate_potato_splits(md, 0):
        mod.check_potato_split(md, protocol, tr, te)
        seen.add(protocol)
        if protocol in ("P1", "P4", "P4f"):
            assert not set(plants[tr]) & set(plants[te])
        if protocol == "P2":
            assert set(plants[tr]) == set(plants[te]), "P2 is designed to share plants across sessions"
    assert seen == {"P0", "P0w", "P1", "P2", "P3", "P4", "P4f"}


def test_leakage_check_fires(pot):
    mod, md, X, audit = pot
    plants = md.plant_id.to_numpy()
    tr = np.flatnonzero(plants <= 40)
    te = np.flatnonzero(plants >= 40)  # plant 40 on both sides
    with pytest.raises(AssertionError, match="PLANT LEAKAGE|row leakage"):
        mod.check_potato_split(md, "P1", tr, te)


def test_p4_covers_every_row_exactly_once(pot):
    mod, md, X, audit = pot
    cnt = np.zeros(len(md), int)
    for protocol, sid, tr, te, inner in mod.enumerate_potato_splits(md, 0):
        if protocol == "P4":
            cnt[te] += 1
    assert (cnt == 1).all()
