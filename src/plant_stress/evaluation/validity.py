"""Permutation test of source temporal validity (docs/preregistration/source_validity_criterion.md).

For each species and task, labels are permuted among putative plants (constant
across a plant's sessions) and the whole nested S1 pipeline is re-run.

Output: outputs/tables/shift/source_validity_perm_<rep>.csv and the null
distributions in outputs/tables/shift/perm_null_<rep>.csv
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import balanced_accuracy_score

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import SHORT, run_split
from plant_stress.features.representations import load_representation
from plant_stress.utils.common import SEED, TABLES_SHIFT

D = TABLES_SHIFT


def nested_s1(F, y, sessions, snv, seed):
    """Pooled held-out-session predictions of the nested S1 pipeline."""
    pred = np.empty(len(y), dtype=object)
    per_session = {}
    for s in np.unique(sessions):
        tr, te = np.flatnonzero(sessions != s), np.flatnonzero(sessions == s)
        r = run_split(F, y, sessions, tr, te, snv, seed, n_jobs=1, keep_all=False)
        pred[te] = r.pred_selected
        per_session[s] = balanced_accuracy_score(y[te], r.pred_selected)
    return balanced_accuracy_score(y, pred.astype(y.dtype)), per_session


def permuted_labels(y, plants, rng):
    """Permute labels at putative-plant level; each plant keeps one label."""
    up = np.unique(plants)
    lab = {p: y[plants == p][0] for p in up}
    assert all((y[plants == p] == lab[p]).all() for p in up), "plant proxy has inconsistent labels"
    perm = dict(zip(up, rng.permutation([lab[p] for p in up])))
    return np.array([perm[p] for p in plants])


def run(rep: str = "mean_spectrum", n_perm: int = 500) -> None:
    md, X, _ = load_dataset()
    F, snv = load_representation(rep, md, X)
    rows, nulls = [], []
    for sp in ["annual_sowthistle", "little_mallow"]:
        m = (md.species == sp).to_numpy()
        Fs, mds = F[m], md[m].reset_index(drop=True)
        sessions = mds.session_date.astype(str).to_numpy()
        plants = mds.putative_plant_id.to_numpy()
        for task in ["five_way", "binary"]:
            y = mds.treatment.to_numpy() if task == "five_way" else mds.stress_binary.to_numpy()
            obs, per_s = nested_s1(Fs, y, sessions, snv, SEED)
            rng = np.random.default_rng(SEED)
            ys = [permuted_labels(y, plants, rng) for _ in range(n_perm)]
            null = Parallel(n_jobs=-1)(delayed(nested_s1)(Fs, yp, sessions, snv, SEED) for yp in ys)
            null = np.array([n[0] for n in null])
            p = (1 + (null >= obs).sum()) / (1 + len(null))
            chance = 1 / len(np.unique(y))
            v2 = all(v > chance for v in per_s.values())
            verdict = ("source temporally valid" if p < 0.05 and v2 else
                       "weakly valid (not consistent across sessions)" if p < 0.05 else
                       "NOT established")
            rows.append({"rep": rep, "species": SHORT[sp], "task": task, "S1_nested_bacc": obs,
                         "per_session_bacc": ";".join(f"{k}:{v:.3f}" for k, v in per_s.items()),
                         "null_mean": null.mean(), "null_q95": np.quantile(null, 0.95), "p_perm": p,
                         "n_perm": len(null), "V1_perm_p_lt_0.05": p < 0.05, "V2_all_sessions_above_chance": v2,
                         "verdict": verdict})
            nulls += [{"rep": rep, "species": SHORT[sp], "task": task, "null_bacc": v} for v in null]
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(D, f"source_validity_perm_{rep}.csv"), index=False)
    pd.DataFrame(nulls).to_csv(os.path.join(D, f"perm_null_{rep}.csv"), index=False)
