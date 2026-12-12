"""External longitudinal validation on the potato HSI dataset.

Dataset: Lapajne J., Susič N., Vončina A., Žibrat U. (2024) Hyperspectral imaging
dataset of potato plants exposed to water-deficient and nematode induced stress.
Zenodo 10.5281/zenodo.14267877 (CC-BY-4.0). data.zip md5 d58ff1f583201853e49f781d916d3e1a.

This dataset is kept logically separate from the sowthistle/mallow study. Its role
is to test the METHODOLOGICAL claim with TRUE plant identities: random,
identity-aware and temporal holdouts answer different questions.

Label mapping (documented in data/external/potato/README.md)
  plant_id   = Pot (1..70) = integer value in imaging<k>/labels.csv
  session    = imaging1/2/3 = DAI 10 / 40 / 70
  water      = Watering column: WW (well watered) / WD (water deficient)
  nematode   = Nematode + Inoculum: Control, GP_L, GP_H, GR_L, GR_H
  treatment10= Treatment column (e.g. WWGPL), 10 classes x 7 plants
Tasks
  water_binary : WD vs WW. Clean: water regime is fully crossed with nematode
                 treatment (35 vs 35 plants, 7 per nematode cell), so it does not
                 mix nematode effects into either class.
  treatment10  : the full 10-way factorial label.
  (No nematode-collapsed task is run: nematode effects are expected to be weak
  and stage-dependent, and collapsing inoculum levels would be an unvalidated
  label merge.)

Protocols (nested; model selection inside training rows only, with inner
splits of the SAME grouping type as the outer protocol)
  P0   naive random row split (5-fold stratified over all 210 signatures)
  P0w  within-session plant CV (each plant appears once per session)
  P1   plant-grouped 7-fold (all sessions of a plant together; sessions shared)
  P2   leave-one-session-out (plants recur in training at other sessions)
  P3   forward: DAI10 -> DAI40 ; DAI10+40 -> DAI70   (plants recur)
  P4   unseen plant AND unseen session: held-out session x plant fold
  P4f  forward + unseen plants
Uncertainty: plant-cluster bootstrap (plants resampled with all their rows).
"""

from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from plant_stress.data.potato import DAI, load_potato  # noqa: F401  (load_potato re-exported for tests/audit)
from plant_stress.evaluation.protocols import build_pipeline, candidate_configs, cfg_name, quiet_fit
from plant_stress.evaluation.stats import boot_ci, metrics, paired_boot_diff
from plant_stress.utils.common import SEED, TABLES_POTATO

OUT = TABLES_POTATO


# --------------------------------------------------------------------------
def inner_splits(kind: str, y, plants, sessions, seed):
    n = len(y)
    if kind == "random":
        k = int(max(2, min(3, np.min(np.unique(y, return_counts=True)[1]))))
        return list(StratifiedKFold(k, shuffle=True, random_state=seed).split(np.zeros(n), y))
    if kind == "plant":
        return list(StratifiedGroupKFold(3, shuffle=True, random_state=seed).split(np.zeros(n), y, plants))
    if kind == "session":
        us = np.unique(sessions)
        if len(us) < 2:
            return inner_splits("plant", y, plants, sessions, seed)
        return [(np.flatnonzero(sessions != s), np.flatnonzero(sessions == s)) for s in us]
    if kind == "plant_session":
        us = np.unique(sessions)
        if len(us) < 2:
            return inner_splits("plant", y, plants, sessions, seed)
        out = []
        folds = list(StratifiedGroupKFold(3, shuffle=True, random_state=seed).split(np.zeros(n), y, plants))
        for s in us:
            for _, te_p in folds:
                tp = set(plants[te_p])
                tr = np.flatnonzero((sessions != s) & ~np.isin(plants, list(tp)))
                te = np.flatnonzero((sessions == s) & np.isin(plants, list(tp)))
                if len(te) and len(np.unique(y[tr])) > 1:
                    out.append((tr, te))
        return out
    raise KeyError(kind)


def score_cfg(cfg, X, y, splits, seed):
    pred = np.empty(len(y), dtype=object)
    cov = np.zeros(len(y), bool)
    for tr, te in splits:
        with quiet_fit():
            p = build_pipeline(cfg, False, len(tr), X.shape[1], seed).fit(X[tr], y[tr])
            pred[te] = p.predict(X[te])
        cov[te] = True
    return balanced_accuracy_score(y[cov], pred[cov].astype(y.dtype))


def fit_select_predict(X, y, plants, sessions, tr, te, inner_kind, seed, configs):
    splits = inner_splits(inner_kind, y[tr], plants[tr], sessions[tr], seed)
    # guard: inner splits respect the grouping they claim
    for a, b in splits:
        if inner_kind in ("plant", "plant_session"):
            assert not set(plants[tr][a]) & set(plants[tr][b]), "inner plant leakage"
        if inner_kind in ("session", "plant_session"):
            assert not set(sessions[tr][a]) & set(sessions[tr][b]), "inner session leakage"
    sc = Parallel(n_jobs=-1)(delayed(score_cfg)(c, X[tr], y[tr], splits, seed) for c in configs)
    best = configs[int(np.argmax(sc))]
    with quiet_fit():
        p = build_pipeline(best, False, len(tr), X.shape[1], seed).fit(X[tr], y[tr])
        return p.predict(X[te]), cfg_name(best), float(np.max(sc))


def enumerate_potato_splits(md: pd.DataFrame, seed: int):
    """Yield (protocol, split_id, tr, te, inner_kind)."""
    plants, sess = md.plant_id.to_numpy(), md.session.to_numpy()
    y = md.treatment10.to_numpy()
    n = len(md)
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), y)):
        yield "P0", f"fold{f}", tr, te, "random"
    for s in (1, 2, 3):
        idx = np.flatnonzero(sess == s)
        for f, (a, b) in enumerate(StratifiedKFold(7, shuffle=True, random_state=seed).split(idx, y[idx])):
            yield "P0w", f"DAI{DAI[s]}_fold{f}", idx[a], idx[b], "random"
    pf = list(StratifiedGroupKFold(7, shuffle=True, random_state=seed).split(np.zeros(n), y, plants))
    for f, (tr, te) in enumerate(pf):
        yield "P1", f"fold{f}", tr, te, "plant"
    for s in (1, 2, 3):
        yield "P2", f"hold_DAI{DAI[s]}", np.flatnonzero(sess != s), np.flatnonzero(sess == s), "session"
    yield "P3", "DAI10->DAI40", np.flatnonzero(sess == 1), np.flatnonzero(sess == 2), "plant"
    yield "P3", "DAI10+40->DAI70", np.flatnonzero(sess <= 2), np.flatnonzero(sess == 3), "session"
    for s in (1, 2, 3):
        for f, (_, te_p) in enumerate(pf):
            hold = set(plants[te_p])
            tr = np.flatnonzero((sess != s) & ~np.isin(plants, list(hold)))
            te = np.flatnonzero((sess == s) & np.isin(plants, list(hold)))
            yield "P4", f"hold_DAI{DAI[s]}_fold{f}", tr, te, "plant_session"
    for name, trs, tes in [("DAI10->DAI40", [1], 2), ("DAI10+40->DAI70", [1, 2], 3)]:
        for f, (_, te_p) in enumerate(pf):
            hold = set(plants[te_p])
            tr = np.flatnonzero(np.isin(sess, trs) & ~np.isin(plants, list(hold)))
            te = np.flatnonzero((sess == tes) & np.isin(plants, list(hold)))
            yield "P4f", f"{name}_fold{f}", tr, te, "plant" if len(trs) == 1 else "plant_session"


def check_potato_split(md, protocol, tr, te):
    plants, sess, sid = md.plant_id.to_numpy(), md.session.to_numpy(), md.sample_id.to_numpy()
    assert not set(sid[tr]) & set(sid[te]), "row leakage"
    if protocol in ("P1", "P4", "P4f"):
        assert not set(plants[tr]) & set(plants[te]), f"{protocol}: PLANT LEAKAGE"
    if protocol in ("P2", "P4"):
        assert not set(sess[tr]) & set(sess[te]), f"{protocol}: SESSION LEAKAGE"
    if protocol in ("P3", "P4f"):
        assert sess[tr].max() < sess[te].min(), f"{protocol}: not forward"


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    configs = candidate_configs()
    all_pred, sel = [], []
    for sensor in ("vnir", "vnir+swir"):
        md, X, bands, audit = load_potato(sensor)
        if sensor == "vnir":
            with open(os.path.join(OUT, "potato_audit.json"), "w") as fh:
                json.dump(audit, fh, indent=2)
            md.to_csv(os.path.join(OUT, "potato_metadata.csv"), index=False)
            print("audit:", audit, "rows:", len(md), flush=True)
        plants, sess = md.plant_id.to_numpy(), md.session.to_numpy()
        for task in ("water_binary", "treatment10"):
            y = md[task].to_numpy()
            for protocol, sid, tr, te, inner in enumerate_potato_splits(md, SEED):
                check_potato_split(md, protocol, tr, te)
                pred, cfg, inner_sc = fit_select_predict(X, y, plants, sess, tr, te, inner, SEED, configs)
                sel.append({"sensor": sensor, "task": task, "protocol": protocol, "split_id": sid, "selected": cfg,
                            "inner_kind": inner, "inner_bacc": inner_sc, "n_train": len(tr), "n_test": len(te)})
                for i, j in enumerate(te):
                    all_pred.append({"sensor": sensor, "task": task, "protocol": protocol, "split_id": sid,
                                     "sample_id": md.sample_id[j], "plant_id": int(plants[j]), "session_date": md.session_date[j],
                                     "y_true": y[j], "y_pred": pred[i]})
                print(f"{sensor:9} {task:12} {protocol:4} {sid:24} {cfg:28} test_bacc={balanced_accuracy_score(y[te], pred):.3f}", flush=True)
            pd.DataFrame(all_pred).to_csv(os.path.join(OUT, "potato_predictions.csv"), index=False)
            pd.DataFrame(sel).to_csv(os.path.join(OUT, "potato_selection.csv"), index=False)
    summarise()


def summarise() -> None:
    P = pd.read_csv(os.path.join(OUT, "potato_predictions.csv"))
    rows, paired = [], []
    for (sensor, task), T in P.groupby(["sensor", "task"]):
        labels = sorted(T.y_true.unique())
        groups = {}
        for protocol, R in T.groupby("protocol"):
            keys = [("pooled", R)]
            if protocol in ("P2", "P3", "P4", "P0w"):
                keys += [(f"DAI{d}", R[R.session_date == f"DAI{d}"]) for d in (10, 40, 70) if (R.session_date == f"DAI{d}").any()]
            for scope, Q in keys:
                m = metrics(Q.y_true, Q.y_pred, labels)
                ci = boot_ci(Q, "plant_id", None, n_boot=2000, seed=SEED)
                rows.append({"sensor": sensor, "task": task, "protocol": protocol, "scope": scope, **m,
                             "ci_plant_lo": ci["lo"], "ci_plant_hi": ci["hi"]})
            groups[protocol] = R
        # paired inflation contrasts on identical rows (all 210 rows: P0, P0w, P1, P2, P4)
        for a, b in [("P2", "P0"), ("P2", "P1"), ("P1", "P0"), ("P4", "P2"), ("P4", "P1"), ("P2", "P0w")]:
            r = paired_boot_diff(groups[a], groups[b], unit="plant_id", n_boot=2000, seed=SEED)
            paired.append({"sensor": sensor, "task": task, "contrast": f"{b} - {a}", **r})
        # forward: P3 vs P4f on identical rows
        for fwd in ("DAI10->DAI40", "DAI10+40->DAI70"):
            a = groups["P3"][groups["P3"].split_id == fwd]
            b = groups["P4f"][groups["P4f"].split_id.str.startswith(fwd + "_")]
            r = paired_boot_diff(b, a, unit="plant_id", n_boot=2000, seed=SEED)
            paired.append({"sensor": sensor, "task": task, "contrast": f"P3 - P4f ({fwd})", **r})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "potato_metrics.csv"), index=False)
    pd.DataFrame(paired).to_csv(os.path.join(OUT, "potato_paired.csv"), index=False)
    M = pd.DataFrame(rows)
    print(M[M.scope == "pooled"][["sensor", "task", "protocol", "n", "bacc", "ci_plant_lo", "ci_plant_hi", "macro_f1", "chance"]].round(3).to_string(index=False))
    print(pd.DataFrame(paired)[["sensor", "task", "contrast", "delta", "lo", "hi"]].round(3).to_string(index=False))
