"""Deployment-matched evaluation tiers between plant-grouped and unseen-session evaluation.

Specified in Amendment A1 of docs/preregistration/potato2021_replication.md (before the 2021
spectra existed); applied to the 2021 potato experiment (pre-specified) and to the 2024 potato
experiment (exploratory: that dataset had already been analysed).

R6 sparse testing         k plants per class of the new session, labelled, added to training.
R7 control-referenced     k untreated control plants of the new session used only as a spectral
                          reference (session control mean subtracted); no target drought labels.
k = 0                     same fixed model under plain leave-one-session-out, same evaluation rows.

This is NOT unseen-session generalisation: R6 uses target labels, R7 uses knowledge of which
target plants are controls. Each tier is reported separately.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from plant_stress.evaluation.protocols import quiet_fit
from plant_stress.utils.common import SEED

N_DRAWS = 20
K = 3


def _model():
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000, class_weight="balanced"))


def _score(m, X, positive):
    d = m.decision_function(X)
    return d if list(m.classes_)[1] == positive else -d


def run_tiers(X: np.ndarray, y: np.ndarray, plants: np.ndarray, sessions: np.ndarray, control: str, positive: str,
              k: int = K, n_draws: int = N_DRAWS, seed: int = SEED, n_boot: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for s in np.unique(sessions):
        tgt = np.flatnonzero(sessions == s)
        src = np.flatnonzero(sessions != s)
        tp = pd.Series(y[tgt], index=plants[tgt])
        for d in range(n_draws):
            ref_c = rng.choice(tp[tp == control].index.unique(), k, replace=False)
            ref_t = rng.choice(tp[tp == positive].index.unique(), k, replace=False)
            used = set(ref_c) | set(ref_t)
            ev = tgt[~np.isin(plants[tgt], list(used))]  # identical evaluation rows for all arms
            add = tgt[np.isin(plants[tgt], list(used))]
            arms = {}
            with quiet_fit():
                m0 = _model().fit(X[src], y[src])
                arms["k0_unseen_session"] = (m0.predict(X[ev]), _score(m0, X[ev], positive))
                m6 = _model().fit(X[np.r_[src, add]], y[np.r_[src, add]])
                arms["R6_sparse_testing"] = (m6.predict(X[ev]), _score(m6, X[ev], positive))
                Xr = X.copy()
                for t in np.unique(sessions[src]):
                    idx = np.flatnonzero(sessions == t)
                    Xr[idx] -= X[idx][y[idx] == control].mean(0)
                refrows = tgt[np.isin(plants[tgt], list(ref_c))]
                Xr[tgt] = X[tgt] - X[refrows].mean(0)
                ev7 = tgt[~np.isin(plants[tgt], list(ref_c))]  # R7 uses only control references
                m7 = _model().fit(Xr[src], y[src])
                arms["R7_control_referenced"] = (m7.predict(Xr[ev]), _score(m7, Xr[ev], positive))
                arms["R7_control_referenced_all_nonref"] = (m7.predict(Xr[ev7]), _score(m7, Xr[ev7], positive))
            for arm, (pred, sc) in arms.items():
                rows_idx = ev7 if arm.endswith("all_nonref") else ev
                yt = y[rows_idx]
                b = balanced_accuracy_score(yt, pred)
                a = roc_auc_score(yt == positive, sc)
                # paired difference to k0 on the same rows, bootstrap over plants
                if arm not in ("k0_unseen_session", "R7_control_referenced_all_nonref"):
                    p0 = arms["k0_unseen_session"][0]
                    pl = plants[ev]
                    up = np.unique(pl)
                    diffs = []
                    for _ in range(n_boot):
                        bi = np.concatenate([np.flatnonzero(pl == u) for u in rng.choice(up, len(up))])
                        if len(np.unique(yt[bi])) < 2:
                            continue
                        diffs.append(balanced_accuracy_score(yt[bi], pred[bi]) - balanced_accuracy_score(yt[bi], p0[bi]))
                    dlo, dhi = np.percentile(diffs, [2.5, 97.5])
                else:
                    dlo = dhi = np.nan
                rows.append({"held_out_session": s, "draw": d, "arm": arm, "n_eval": len(rows_idx), "bacc": b, "auc": a,
                             "delta_vs_k0": b - balanced_accuracy_score(yt, arms["k0_unseen_session"][0])
                             if arm not in ("k0_unseen_session", "R7_control_referenced_all_nonref") else np.nan,
                             "delta_lo": dlo, "delta_hi": dhi})
    return pd.DataFrame(rows)


def summarise_tiers(R: pd.DataFrame) -> pd.DataFrame:
    g = R.groupby(["arm", "held_out_session"]).agg(bacc=("bacc", "mean"), bacc_sd=("bacc", "std"), auc=("auc", "mean"),
                                                   delta_vs_k0=("delta_vs_k0", "mean"),
                                                   draws_delta_ci_excl0=("delta_lo", lambda v: np.nan)).reset_index()
    frac = R.dropna(subset=["delta_lo"]).assign(pos=lambda d: d.delta_lo > 0).groupby(["arm", "held_out_session"]).pos.mean()
    g = g.drop(columns="draws_delta_ci_excl0").merge(frac.rename("share_draws_ci_above0").reset_index(),
                                                      on=["arm", "held_out_session"], how="left")
    pooled = R.groupby(["arm", "draw"]).agg(bacc=("bacc", "mean"), auc=("auc", "mean"),
                                            delta=("delta_vs_k0", "mean")).groupby("arm").agg(
        bacc=("bacc", "mean"), bacc_p2_5=("bacc", lambda v: np.percentile(v, 2.5)),
        bacc_p97_5=("bacc", lambda v: np.percentile(v, 97.5)), auc=("auc", "mean"), delta_vs_k0=("delta", "mean"),
        delta_p2_5=("delta", lambda v: np.percentile(v, 2.5)), delta_p97_5=("delta", lambda v: np.percentile(v, 97.5))
    ).reset_index().assign(held_out_session="mean_over_sessions")
    return pd.concat([g, pooled], ignore_index=True)


def run_potato2024() -> pd.DataFrame:
    """Exploratory application to the 2024 experiment (VNIR, water deficit)."""
    import os

    from plant_stress.data.potato import load_potato
    from plant_stress.utils.common import TABLES

    md, X, _, _ = load_potato("vnir")
    R = run_tiers(X, md.water_binary.to_numpy(), md.plant_id.to_numpy(), md.session.to_numpy(), "WW", "WD")
    out = TABLES / "deployment_tiers"
    os.makedirs(out, exist_ok=True)
    R.to_csv(out / "potato2024_tiers_draws.csv", index=False)
    S = summarise_tiers(R).assign(dataset="potato2024", status="exploratory")
    S.to_csv(out / "potato2024_tiers_summary.csv", index=False)
    return S


def run_potato2021(k_tiles: int = 4) -> pd.DataFrame:
    """Pre-specified application (Amendment A1) to the 2021 experiment (VNIR, primary 47 plants)."""
    import os

    from plant_stress.data.potato2021 import load_potato2021
    from plant_stress.utils.common import TABLES

    md, X, _ = load_potato2021("vnir", k=k_tiles, primary=True)
    R = run_tiers(X, md.water.to_numpy(), md.plant_id.to_numpy(), md.session.to_numpy(), "control", "drought")
    out = TABLES / "deployment_tiers"
    os.makedirs(out, exist_ok=True)
    R.to_csv(out / f"potato2021_k{k_tiles}_tiers_draws.csv", index=False)
    S = summarise_tiers(R).assign(dataset=f"potato2021_k{k_tiles}", status="pre-specified (Amendment A1)")
    S.to_csv(out / f"potato2021_k{k_tiles}_tiers_summary.csv", index=False)
    return S
