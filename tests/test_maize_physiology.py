"""Extension A (E5) checks on synthetic data: interaction formula, pot-whole bootstrap, split rules."""
import numpy as np
import pandas as pd
import pytest

from plant_stress.evaluation import maize_physiology as mp


def _synthetic(tmp_path, monkeypatch, phys_hold=0.8, spec_hold=0.5, phys_grp=0.7, spec_grp=0.9):
    rng = np.random.default_rng(0)
    pots = np.repeat([f"p{i}" for i in range(20)], 4)
    y = np.repeat(np.arange(20) % 2, 4)
    sid = [f"{p}|{k}" for p, k in zip(pots, np.tile(range(4), 20))]
    rows = []
    for proto, acc in (("T1 pot-grouped", {"physiology": phys_grp, "spectra": spec_grp}),
                       ("T2 unseen time block", {"physiology": phys_hold, "spectra": spec_hold})):
        for f in ("physiology", "spectra", "spectra PCA-3"):
            a = acc.get(f, 0.5)
            correct = rng.random(len(y)) < a
            pred = np.where(correct, y, 1 - y)
            rows.append(pd.DataFrame({"sample_id": sid, "pot": pots, "date": 0, "y": y, "block": "b",
                                      "protocol": proto, "features": f, "prob": pred * 0.8 + 0.1, "pred": pred}))
    monkeypatch.setattr(mp, "OUT", tmp_path)
    pd.concat(rows).to_csv(tmp_path / "predictions_TF.csv", index=False)


def test_interaction_formula_matches_marginals(tmp_path, monkeypatch):
    _synthetic(tmp_path, monkeypatch)
    R = mp.summarise("TF", n_boot=200)
    m = R["metrics"].set_index(["protocol", "features"]).bacc
    I = (m["T2 unseen time block", "physiology"] - m["T2 unseen time block", "spectra"]) - (
        m["T1 pot-grouped", "physiology"] - m["T1 pot-grouped", "spectra"])
    row = R["interaction"].iloc[0]
    assert row.estimate == pytest.approx(I)
    assert row.lo <= row.estimate <= row.hi
    assert row.decision.startswith(("replicated", "opposite", "inconclusive"))


def test_bootstrap_keeps_pots_whole():
    pots = np.array(["a", "a", "b", "b", "b", "c"])
    for i in mp._boot_rows(pots, 50, seed=1):
        drawn = pd.Series(pots[i]).value_counts()
        size = pd.Series(pots).value_counts()
        assert all(drawn[p] % size[p] == 0 for p in drawn.index)


def test_split_checks_reject_pot_leakage():
    J = pd.DataFrame({"pot": ["a", "a", "b", "b"], "y": [0, 0, 1, 1], "block": ["x", "y", "x", "y"]})
    leaky = {"T1 pot-grouped": [(np.array([0, 2]), np.array([1, 3])), (np.array([1, 3]), np.array([0, 2]))]}
    with pytest.raises(AssertionError):
        mp._checks(J, leaky, "TF")
    ok = {"T2 unseen time block": [(np.array([1, 3]), np.array([0, 2])), (np.array([0, 2]), np.array([1, 3]))]}
    mp._checks(J, ok, "TF")
