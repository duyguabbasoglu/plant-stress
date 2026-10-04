"""Summarise learned-model predictions.

Uncertainty is reported in two separate layers:
  * seed variation: mean, SD, min, max of pooled balanced accuracy over seeds
  * sampling uncertainty: acquisition-within-session bootstrap CI per seed
    (bootstrap applied to acquisition-level aggregated predictions only)
S2 rows are the S5 predictions restricted to the shared dates (identical training set).
Paired deltas vs the ROI mean-spectrum classical baseline are computed per seed on
identical rows.

Output: outputs/tables/deep/learned_models_summary.csv, learned_models_seed_level.csv
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, f1_score

from plant_stress.evaluation.protocols import SHARED_DATES, SHORT
from plant_stress.evaluation.stats import boot_ci, paired_boot_diff
from plant_stress.utils.common import SEED, TABLES_DEEP, TABLES_SHIFT


def direction(r):
    return SHORT[r["source"]] if r["source"] == r["target"] else f"{SHORT[r['source']]}->{SHORT[r['target']]}"


def summarise() -> None:
    P = pd.read_csv(os.path.join(TABLES_DEEP, "predictions_deep.csv"), dtype=str).fillna("")
    P["seed"] = P.seed.astype(int)
    s2 = P[(P.protocol == "S5") & P.session_date.isin(SHARED_DATES)].assign(protocol="S2")
    P = pd.concat([P, s2])
    P["direction"] = P.apply(direction, axis=1)
    B = pd.read_csv(os.path.join(TABLES_SHIFT, "predictions_mean_spectrum.csv"), dtype=str).fillna("")
    B["direction"] = B.apply(direction, axis=1)
    seed_rows = []
    for (model, task, proto, dirn, seed), R in P.groupby(["model", "task", "protocol", "direction", "seed"]):
        ci = boot_ci(R, "sample_id", "session_date", n_boot=1000, seed=SEED)
        base = B[(B.task == task) & (B.protocol == proto) & (B.direction == dirn)]
        pdiff = paired_boot_diff(base, R, unit="sample_id", strata="session_date", n_boot=1000, seed=SEED) \
            if len(base) == len(R) else {"delta": np.nan, "lo": np.nan, "hi": np.nan}
        seed_rows.append({"model": model, "task": task, "protocol": proto, "direction": dirn, "seed": seed, "n": len(R),
                          "bacc": balanced_accuracy_score(R.y_true, R.y_pred),
                          "macro_f1": f1_score(R.y_true, R.y_pred, average="macro", zero_division=0),
                          "ci_acq_lo": ci["lo"], "ci_acq_hi": ci["hi"],
                          "delta_vs_mean_spectrum": pdiff["delta"], "delta_lo": pdiff["lo"], "delta_hi": pdiff["hi"]})
    S = pd.DataFrame(seed_rows)
    S.to_csv(os.path.join(TABLES_DEEP, "learned_models_seed_level.csv"), index=False)
    agg = S.groupby(["model", "task", "protocol", "direction"]).agg(
        n_seeds=("seed", "nunique"), n=("n", "first"), bacc_mean=("bacc", "mean"), bacc_sd=("bacc", "std"),
        bacc_min=("bacc", "min"), bacc_max=("bacc", "max"), macro_f1_mean=("macro_f1", "mean"),
        ci_acq_lo_mean=("ci_acq_lo", "mean"), ci_acq_hi_mean=("ci_acq_hi", "mean"),
        delta_vs_mean_mean=("delta_vs_mean_spectrum", "mean"),
        n_seeds_delta_ci_above0=("delta_lo", lambda x: int((x > 0).sum())),
        n_seeds_delta_ci_below0=("delta_hi", lambda x: int((x < 0).sum()))).reset_index()
    base_rows = []
    for (task, proto, dirn), R in B[B.protocol.isin(["S1", "S2", "S3", "S5"])].groupby(["task", "protocol", "direction"]):
        base_rows.append({"task": task, "protocol": proto, "direction": dirn, "mean_spectrum_bacc": balanced_accuracy_score(R.y_true, R.y_pred)})
    agg = agg.merge(pd.DataFrame(base_rows), on=["task", "protocol", "direction"], how="left")
    agg.to_csv(os.path.join(TABLES_DEEP, "learned_models_summary.csv"), index=False)
    runs = pd.read_csv(os.path.join(TABLES_DEEP, "runs_deep.csv"))
    print(runs.groupby("model")[["seconds", "best_epoch", "val_bacc"]].describe().round(2).to_string())
    pd.set_option("display.width", 250)
    print(agg.round(3).to_string(index=False))
