"""Representation ablation on identical test rows.

For each representation with saved shift predictions, and for S1 (per species),
S2/S3 (pooled over the two shared dates, per direction) and S5 (per direction):
  * metrics with CIs (from shift_metrics_<rep>.csv, produced by plant_stress.evaluation.shift_summary)
  * paired bootstrap delta vs the ROI mean-spectrum baseline on the SAME rows
    (acquisitions resampled within test session)

Species-identity diagnostic: how well does each representation predict
SPECIES on the two shared dates with leave-one-date-out (train on one shared date,
test on the other)? Species and date are not confounded within this subset.

Outputs (outputs/tables/representations/): representation_ablation.csv,
representation_paired_vs_mean.csv, species_identity_diagnostic.csv
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import SHARED_DATES, SHORT, build_pipeline, quiet_fit
from plant_stress.evaluation.stats import paired_boot_diff
from plant_stress.features.representations import REPRESENTATIONS as ORDER
from plant_stress.features.representations import load_representation
from plant_stress.utils.common import SEED, TABLES_REPR, TABLES_SHIFT

D = TABLES_SHIFT
T = TABLES_REPR
BASE = "mean_spectrum"


def direction(r):
    return SHORT[r["source"]] if r["source"] == r["target"] else f"{SHORT[r['source']]}->{SHORT[r['target']]}"


def load_preds(rep):
    P = pd.read_csv(os.path.join(D, f"predictions_{rep}.csv"), dtype=str).fillna("")
    P["direction"] = P.apply(direction, axis=1)
    return P


def cells(P):
    """(task, protocol, direction) -> prediction rows for the primary comparison cells."""
    out = {}
    for (task, proto, dirn), R in P.groupby(["task", "protocol", "direction"]):
        if proto in ("S1", "S2", "S3", "S5"):
            out[(task, proto, dirn)] = R
    return out


def run() -> None:
    os.makedirs(T, exist_ok=True)
    reps = [r for r in ORDER if os.path.exists(os.path.join(D, f"predictions_{r}.csv"))
            and os.path.exists(os.path.join(D, f"shift_metrics_{r}.csv"))]
    print("representations:", reps)
    M = pd.concat([pd.read_csv(os.path.join(D, f"shift_metrics_{r}.csv")) for r in reps])
    M = M[M.scope.isin(["pooled", "pooled_shared_dates"]) & M.protocol.isin(["S0", "S0p", "S1", "S2", "S3", "S4", "S5"])]
    M["rep"] = pd.Categorical(M.rep, ORDER, ordered=True)
    M = M.sort_values(["task", "protocol", "direction", "rep"])
    M.to_csv(os.path.join(T, "representation_ablation.csv"), index=False)

    base = cells(load_preds(BASE))
    rows = []
    for r in reps:
        if r == BASE:
            continue
        c = cells(load_preds(r))
        for key, A in base.items():
            if key not in c:
                continue
            res = paired_boot_diff(A, c[key], unit="sample_id", strata="session_date", n_boot=2000, seed=SEED)
            rows.append({"rep": r, "task": key[0], "protocol": key[1], "direction": key[2], "n": len(A),
                         "bacc_base": balanced_accuracy_score(A.y_true, A.y_pred),
                         "bacc_rep": balanced_accuracy_score(c[key].set_index("sample_id").loc[A.sample_id].y_true,
                                                             c[key].set_index("sample_id").loc[A.sample_id].y_pred),
                         "delta_vs_mean": res["delta"], "delta_lo": res["lo"], "delta_hi": res["hi"],
                         "ci_excludes_0": bool(res["lo"] > 0 or res["hi"] < 0)})
    pd.DataFrame(rows).to_csv(os.path.join(T, "representation_paired_vs_mean.csv"), index=False)

    # ---- species-identity diagnostic on shared dates ----
    md, X, wl = load_dataset()
    shared = md.session_date.astype(str).isin(SHARED_DATES).to_numpy()
    y = md.species.to_numpy()
    dates = md.session_date.astype(str).to_numpy()
    diag = []
    for r in reps:
        F, snv = load_representation(r, md, X)
        pred = np.empty(len(y), dtype=object)
        for d in SHARED_DATES:
            tr = np.flatnonzero(shared & (dates != d))
            te = np.flatnonzero(shared & (dates == d))
            with quiet_fit():
                p = build_pipeline({"family": "logreg_l2", "C": 1.0}, snv, len(tr), F.shape[1], SEED).fit(F[tr], y[tr])
                pred[te] = p.predict(F[te])
        idx = np.flatnonzero(shared)
        diag.append({"rep": r, "n_features": F.shape[1], "species_bacc_leave_one_shared_date_out":
                     balanced_accuracy_score(y[idx], pred[idx].astype(str))})
    pd.DataFrame(diag).to_csv(os.path.join(T, "species_identity_diagnostic.csv"), index=False)
    pd.set_option("display.width", 250)
    print(M[["task", "protocol", "direction", "rep", "bacc", "ci_acq_lo", "ci_acq_hi"]].round(3).to_string(index=False))
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print(pd.DataFrame(diag).round(3).to_string(index=False))
