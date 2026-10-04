"""Per-session and per-class error analysis of the primary (source-selected) predictions.

Questions: is temporal failure concentrated in one held-out session or systematic? Do
predictions collapse onto one class? Which stress classes fail first when moving from a
random split to an unseen session and to an unseen species? Reads saved predictions
only (no model fitting).

Cells
  weeds (ROI mean spectrum)  S1 per held-out session, S5 per target session; 5-way and binary
  potato (VNIR)              P1 (true-plant-grouped), P2 (held-out session), P4 (unseen plant
                             and session) per test session; water deficit and 10-way
Each cell also has a ``pooled`` row. CIs: weeds acquisitions resampled (within session for
pooled rows); potato plants resampled.

Outputs (outputs/tables/error_analysis/)
  per_session_errors.csv        one row per dataset x task x protocol x direction x test session
  per_session_confusion.csv     long-format confusion counts for the same cells
  class_recall_by_protocol.csv  weeds 5-way: per-class recall and prediction share under S0 / S1 / S5
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from sklearn.metrics import confusion_matrix, recall_score

from plant_stress.evaluation.protocols import SHORT
from plant_stress.evaluation.stats import boot_ci, metrics
from plant_stress.utils.common import SEED, TABLES_ERRORS, TABLES_POTATO, TABLES_SHIFT

N_BOOT = 2000
FIVE = ["standard", "drought", "overwater", "highfert", "lowfert"]


def _direction(r) -> str:
    return SHORT[r["source"]] if r["source"] == r["target"] else f"{SHORT[r['source']]}->{SHORT[r['target']]}"


def collapse_stats(y_pred) -> dict:
    """How concentrated the predictions are on a single class (ties broken alphabetically)."""
    vc = pd.Series(np.asarray(y_pred, dtype=str)).value_counts()
    vc = vc.sort_index().sort_values(ascending=False, kind="stable")
    return {"n_pred_classes": int(len(vc)), "dominant_pred_class": str(vc.index[0]),
            "dominant_pred_share": float(vc.iloc[0] / vc.sum())}


def _cell(key: dict, Q: pd.DataFrame, labels: list, unit: str, strata: str | None):
    m = metrics(Q.y_true, Q.y_pred, labels)
    ci = boot_ci(Q, unit, strata, n_boot=N_BOOT, seed=SEED)
    row = {**key, "n": m["n"], "bacc": m["bacc"], "ci_lo": ci["lo"], "ci_hi": ci["hi"], "macro_f1": m["macro_f1"],
           "chance": m["chance"], "ci_above_chance": bool(np.isfinite(ci["lo"]) and ci["lo"] > m["chance"]),
           **collapse_stats(Q.y_pred),
           "recall_by_class": ";".join(f"{lab}:{m[f'recall__{lab}']:.3f}" for lab in labels)}
    cm = confusion_matrix(Q.y_true.astype(str), Q.y_pred.astype(str), labels=[str(x) for x in labels])
    conf = [{**key, "true": labels[i], "pred": labels[j], "count": int(cm[i, j])}
            for i in range(len(labels)) for j in range(len(labels))]
    return row, conf


def run() -> None:
    os.makedirs(TABLES_ERRORS, exist_ok=True)
    rows, conf = [], []

    P = pd.read_csv(os.path.join(TABLES_SHIFT, "predictions_mean_spectrum.csv"), dtype=str).fillna("")
    P["direction"] = P.apply(_direction, axis=1)
    for task in ("five_way", "binary"):
        T = P[P.task == task]
        labels = sorted(T.y_true.unique())
        for proto in ("S1", "S5"):
            for dirn, R in T[T.protocol == proto].groupby("direction"):
                key = {"dataset": "weeds", "representation": "mean_spectrum", "task": task, "protocol": proto, "direction": dirn}
                r, c = _cell({**key, "test_session": "pooled"}, R, labels, "sample_id", "session_date")
                rows.append(r)
                conf += c
                for sess, Q in R.groupby("session_date"):
                    r, c = _cell({**key, "test_session": sess}, Q, labels, "sample_id", None)
                    rows.append(r)
                    conf += c

    pp = os.path.join(TABLES_POTATO, "potato_predictions.csv")
    if os.path.exists(pp):
        PP = pd.read_csv(pp, dtype={"y_true": str, "y_pred": str})
        PP = PP[PP.sensor == "vnir"]
        for task in ("water_binary", "treatment10"):
            T = PP[PP.task == task]
            labels = sorted(T.y_true.unique())
            for proto in ("P1", "P2", "P4"):
                R = T[T.protocol == proto]
                key = {"dataset": "potato", "representation": "vnir_snv", "task": task, "protocol": proto, "direction": "potato"}
                r, c = _cell({**key, "test_session": "pooled"}, R, labels, "plant_id", None)
                rows.append(r)
                conf += c
                for sess, Q in R.groupby("session_date"):
                    r, c = _cell({**key, "test_session": sess}, Q, labels, "plant_id", None)
                    rows.append(r)
                    conf += c

    # which classes fail first: same target species under S0 (random), S1 (unseen session), S5 (unseen species)
    rec_rows = []
    F5 = P[P.task == "five_way"]
    for tgt, other in (("annual_sowthistle", "little_mallow"), ("little_mallow", "annual_sowthistle")):
        cells = {"S0 random split": F5[(F5.protocol == "S0") & (F5.target == tgt)],
                 "S1 unseen session": F5[(F5.protocol == "S1") & (F5.target == tgt)],
                 f"S5 trained on {SHORT[other]}": F5[(F5.protocol == "S5") & (F5.target == tgt)]}
        for name, Q in cells.items():
            rec = recall_score(Q.y_true, Q.y_pred, labels=FIVE, average=None, zero_division=0)
            share = Q.y_pred.value_counts(normalize=True)
            for lab, r in zip(FIVE, rec):
                rec_rows.append({"target_species": SHORT[tgt], "protocol": name, "class": lab, "recall": float(r),
                                 "share_of_predictions": float(share.get(lab, 0.0)), "n": len(Q)})

    E = pd.DataFrame(rows)
    E.to_csv(os.path.join(TABLES_ERRORS, "per_session_errors.csv"), index=False)
    pd.DataFrame(conf).to_csv(os.path.join(TABLES_ERRORS, "per_session_confusion.csv"), index=False)
    pd.DataFrame(rec_rows).to_csv(os.path.join(TABLES_ERRORS, "class_recall_by_protocol.csv"), index=False)
    pd.set_option("display.width", 220)
    print(E[["dataset", "task", "protocol", "direction", "test_session", "n", "bacc", "ci_lo", "ci_hi",
             "dominant_pred_class", "dominant_pred_share"]].round(3).to_string(index=False))
