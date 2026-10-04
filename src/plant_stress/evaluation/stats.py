"""Metrics and bootstrap CIs computed from saved prediction tables.

Resampling units (see docs/METHODOLOGY.md, "Uncertainty")
--------------------------------------------
Primary dataset (no true plant IDs):

* ``acq_within_session`` — resample acquisitions with replacement *within each
  test session* (stratified by session). Inside one session every acquisition
  is a distinct plant (6 plants x 5 treatments), so within one date this is a
  plant-level bootstrap. Across pooled sessions the same (unidentifiable) plants
  recur, so this interval is anti-conservative for pooled multi-session
  estimates; it is the only option when a protocol has a single test date.
* ``session`` — cluster bootstrap over test sessions (v1 convention). Honest
  about temporal clustering but extremely coarse with 3-5 sessions.

External potato dataset (true plant IDs): ``plant`` — cluster bootstrap over
plant identifiers.

Deep models: seed variation is reported separately (mean/SD over seeds);
bootstrap is applied only to acquisition-level aggregated predictions.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, f1_score, recall_score


def metrics(y_true, y_pred, labels=None) -> dict:
    y_true, y_pred = np.asarray(y_true), np.asarray(y_pred)
    labels = labels if labels is not None else sorted(set(y_true))
    out = {
        "n": len(y_true),
        "bacc": balanced_accuracy_score(y_true, y_pred),
        "macro_f1": f1_score(y_true, y_pred, labels=labels, average="macro", zero_division=0),
        "chance": 1.0 / len(set(y_true)),
    }
    rec = recall_score(y_true, y_pred, labels=labels, average=None, zero_division=0)
    for l, r in zip(labels, rec):
        out[f"recall__{l}"] = r
    return out


def _resample_index(units: np.ndarray, strata: np.ndarray | None, rng) -> np.ndarray:
    """Indices of rows drawn by resampling ``units`` (clusters) within ``strata``."""
    idx = []
    strata = np.zeros(len(units), int) if strata is None else strata
    for st in np.unique(strata):
        m = strata == st
        u = np.unique(units[m])
        drawn = rng.choice(u, size=len(u), replace=True)
        for d in drawn:
            idx.append(np.flatnonzero(m & (units == d)))
    return np.concatenate(idx)


def boot_ci(df: pd.DataFrame, unit: str, strata: str | None = None, metric: str = "bacc",
            n_boot: int = 2000, seed: int = 0, alpha: float = 0.05) -> dict:
    """Percentile CI for a metric over a predictions frame (y_true, y_pred)."""
    yt, yp = df["y_true"].to_numpy(), df["y_pred"].to_numpy()
    units = df[unit].astype(str).to_numpy()
    st = df[strata].astype(str).to_numpy() if strata else None
    fn = _metric_fn(metric)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        i = _resample_index(units, st, rng)
        if len(set(yt[i])) < 2:
            continue
        vals.append(fn(yt[i], yp[i]))
    point = fn(yt, yp)
    if not vals:
        return {"point": point, "lo": np.nan, "hi": np.nan, "n_boot": 0}
    return {"point": point, "lo": float(np.percentile(vals, 100 * alpha / 2)),
            "hi": float(np.percentile(vals, 100 * (1 - alpha / 2))), "n_boot": len(vals)}


def paired_boot_diff(a: pd.DataFrame, b: pd.DataFrame, unit: str, strata: str | None = None,
                     metric: str = "bacc", n_boot: int = 2000, seed: int = 0, key: str = "sample_id") -> dict:
    """Bootstrap CI of metric(b) - metric(a) on the SAME test rows (paired).

    ``a`` and ``b`` must contain identical ``key`` sets; rows are aligned by key
    and resampled jointly, so the difference reflects only the change in
    predictions, not a change in the evaluated samples.
    """
    a = a.set_index(key).sort_index()
    b = b.set_index(key).sort_index()
    if not a.index.equals(b.index):
        raise ValueError("paired comparison requires identical test rows")
    if not (a["y_true"] == b["y_true"]).all():
        raise ValueError("paired comparison requires identical labels")
    yt, pa, pb = a["y_true"].to_numpy(), a["y_pred"].to_numpy(), b["y_pred"].to_numpy()
    units = a[unit].astype(str).to_numpy() if unit != key else a.index.astype(str).to_numpy()
    st = a[strata].astype(str).to_numpy() if strata else None
    fn = _metric_fn(metric)
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(n_boot):
        i = _resample_index(units, st, rng)
        if len(set(yt[i])) < 2:
            continue
        d.append(fn(yt[i], pb[i]) - fn(yt[i], pa[i]))
    d = np.asarray(d)
    return {"delta": fn(yt, pb) - fn(yt, pa), "lo": float(np.percentile(d, 2.5)), "hi": float(np.percentile(d, 97.5)),
            "p_le_0": float((d <= 0).mean()), "n_boot": len(d)}


def _metric_fn(metric: str):
    return {
        "bacc": balanced_accuracy_score,
        "macro_f1": lambda a, b: f1_score(a, b, average="macro", zero_division=0),
    }[metric]
