"""Cube / patch guards for the learned spectral-spatial models."""

from __future__ import annotations

import numpy as np
import pytest

from plant_stress.models.deep import Acq, TrainPCA, assert_patch_disjoint, sample_patches, train_and_predict


def toy_acqs(n=18, bands=20, seed=0):
    rng = np.random.default_rng(seed)
    acqs, labels, sessions = {}, {}, {}
    for i in range(n):
        mask = np.zeros((20, 20), bool)
        mask[3:17, 4:15] = True
        c = ["a", "b", "c"][i % 3]
        base = np.linspace(0.1, 0.5, bands) + 0.05 * (i % 3)
        pix = (base + rng.normal(0, 0.02, (mask.sum(), bands))).astype(np.float32)
        sid = f"acq{i}"
        acqs[sid] = Acq(sid, mask, pix)
        labels[sid] = c
        sessions[sid] = f"s{i % 3}"
    return acqs, labels, sessions


def test_patch_guard_raises_on_shared_acquisition():
    with pytest.raises(AssertionError, match="PATCH LEAKAGE"):
        assert_patch_disjoint(np.array(["a", "a", "b"]), np.array(["c"]), np.array(["b", "d"]))
    assert_patch_disjoint(np.array(["a", "b"]), np.array(["c"]), np.array(["d"]))


def test_pca_is_fitted_on_training_acquisitions_only():
    acqs, labels, _ = toy_acqs()
    tr = [f"acq{i}" for i in range(12)]
    p1 = TrainPCA(4, seed=0).fit([acqs[s] for s in tr])
    acqs2 = dict(acqs)
    for i in range(12, 18):
        s = f"acq{i}"
        acqs2[s] = Acq(s, acqs[s].mask, acqs[s].pix * 5 + 3)
    p2 = TrainPCA(4, seed=0).fit([acqs2[s] for s in tr])
    assert np.allclose(p1.W_, p2.W_) and np.allclose(p1.mu_, p2.mu_)
    assert p1.fitted_on_ == sorted(tr)


def test_patches_stay_inside_their_acquisition():
    acqs, _, _ = toy_acqs()
    a = acqs["acq0"]
    img = np.zeros(a.mask.shape + (3,), np.float32)
    img[a.mask] = 1.0
    P = sample_patches(img, a.mask, 50, 5, np.random.default_rng(0), augment=False)
    assert P.shape == (50, 3, 5, 5)
    assert np.all(P[:, :, 2, 2] == 1.0), "patch centre must be an ROI pixel of this acquisition"


@pytest.mark.parametrize("kind", ["mil", "cnn"])
def test_training_is_blind_to_test_labels_and_rejects_overlap(kind):
    acqs, labels, sessions = toy_acqs()
    tr = [s for s in acqs if sessions[s] == "s0"] + [s for s in acqs if sessions[s] == "s1"][:3]
    va = [s for s in acqs if sessions[s] == "s1"][3:]
    te = [s for s in acqs if sessions[s] == "s2"]
    kw = dict(epochs=3, patience=3, bag_k=16, n_patch_train=4, n_patch_eval=4, patch=5, n_eval_bags=2)
    r1 = train_and_predict(kind, acqs, labels, tr, va, te, ["a", "b", "c"], seed=0, **kw)
    lab2 = dict(labels)
    for s in te:
        lab2[s] = {"a": "b", "b": "c", "c": "a"}[labels[s]]
    r2 = train_and_predict(kind, acqs, lab2, tr, va, te, ["a", "b", "c"], seed=0, **kw)
    assert r1["pred"] == r2["pred"], "test labels influenced training"
    with pytest.raises(AssertionError, match="PATCH LEAKAGE"):
        train_and_predict(kind, acqs, labels, tr, va, te + [tr[0]], ["a", "b", "c"], seed=0, **kw)
