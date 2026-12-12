"""Extension E2 — independent-experiment replication on the 2021 potato dataset.

Analysis plan (frozen before any spectrum was downloaded):
``docs/preregistration/potato2021_replication.md``. Data adapter: ``plant_stress.data.potato2021``.

Protocols Q0 random, Q0w within-session, Q1 plant-grouped, Q2 leave-one-session-out, Q3 forward,
Q4 unseen plant + unseen session, Q1c/Q2c within cultivar, C1 leave-one-cultivar-out.
Nested selection over the repository's 15-configuration grid with inner splits of the same
grouping type as the outer protocol. Unit: plant x session; CIs: plant-cluster bootstrap.
Outputs: outputs/tables/potato2021/
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import balanced_accuracy_score, confusion_matrix, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from plant_stress.data.potato2021 import load_potato2021
from plant_stress.evaluation.potato import inner_splits, score_cfg
from plant_stress.evaluation.protocols import build_pipeline, candidate_configs, cfg_name, quiet_fit
from plant_stress.evaluation.stats import boot_ci, metrics, paired_boot_diff
from plant_stress.utils.common import SEED, TABLES

OUT = TABLES / "potato2021"
N_BOOT = 2000


# --------------------------------------------------------------------------
def enumerate_splits(md: pd.DataFrame, seed: int = SEED):
    """Yield (protocol, split_id, train_idx, test_idx, inner_kind)."""
    plants, sess, strat, cult = (md.plant_id.to_numpy(), md.session.to_numpy(), md.strat.to_numpy(),
                                 md.cultivar.to_numpy())
    n = len(md)
    S = sorted(np.unique(sess))
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), strat)):
        yield "Q0", f"fold{f}", tr, te, "random"
    for s in S:
        idx = np.flatnonzero(sess == s)
        for f, (a, b) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(idx, strat[idx])):
            yield "Q0w", f"S{s}_fold{f}", idx[a], idx[b], "random"
    pf = list(StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), strat, plants))
    for f, (tr, te) in enumerate(pf):
        yield "Q1", f"fold{f}", tr, te, "plant"
    for s in S:
        yield "Q2", f"hold_S{s}", np.flatnonzero(sess != s), np.flatnonzero(sess == s), "session"
    for k in S[:-1]:
        tr = np.flatnonzero(sess <= k)
        yield "Q3", f"S1-{k}->S{k + 1}", tr, np.flatnonzero(sess == k + 1), "plant" if k == S[0] else "session"
    for s in S:
        for f, (_, te_p) in enumerate(pf):
            hold = np.unique(plants[te_p])
            tr = np.flatnonzero((sess != s) & ~np.isin(plants, hold))
            te = np.flatnonzero((sess == s) & np.isin(plants, hold))
            yield "Q4", f"hold_S{s}_fold{f}", tr, te, "plant_session"
    for c in ("KK", "KS"):
        ci = np.flatnonzero(cult == c)
        for f, (a, b) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=seed)
                                   .split(np.zeros(len(ci)), strat[ci], plants[ci])):
            yield "Q1c", f"{c}_fold{f}", ci[a], ci[b], "plant"
        for s in S:
            yield "Q2c", f"{c}_hold_S{s}", ci[sess[ci] != s], ci[sess[ci] == s], "session"
        yield "C1", f"train_{'KS' if c == 'KK' else 'KK'}->test_{c}", np.flatnonzero(cult != c), ci, "session"


def check_split(md: pd.DataFrame, protocol: str, tr, te) -> None:
    plants, sess, cult, sid = md.plant_id.to_numpy(), md.session.to_numpy(), md.cultivar.to_numpy(), md.sample_id.to_numpy()
    assert len(tr) and len(te)
    assert not set(sid[tr]) & set(sid[te]), "row leakage"
    if protocol in ("Q1", "Q4", "Q1c", "C1"):
        assert not set(plants[tr]) & set(plants[te]), f"{protocol}: PLANT LEAKAGE"
    if protocol in ("Q2", "Q4", "Q2c"):
        assert not set(sess[tr]) & set(sess[te]), f"{protocol}: SESSION LEAKAGE"
    if protocol == "Q3":
        assert sess[tr].max() < sess[te].min(), "Q3 not forward"
    if protocol == "C1":
        assert not set(cult[tr]) & set(cult[te]), "C1: CULTIVAR LEAKAGE"


def _wd_score(model, X):
    d = np.asarray(model.decision_function(X))
    classes = list(model.classes_) if hasattr(model, "classes_") else list(model[-1].classes_)
    if d.ndim == 2:
        return d[:, classes.index("drought")] - d[:, classes.index("control")]
    return d if classes[1] == "drought" else -d


def fit_select_predict(X, y, plants, sessions, tr, te, inner_kind, seed, configs):
    splits = inner_splits(inner_kind, y[tr], plants[tr], sessions[tr], seed)
    for a, b in splits:
        if inner_kind in ("plant", "plant_session"):
            assert not set(plants[tr][a]) & set(plants[tr][b]), "inner plant leakage"
        if inner_kind in ("session", "plant_session"):
            assert not set(sessions[tr][a]) & set(sessions[tr][b]), "inner session leakage"
    sc = Parallel(n_jobs=-1)(delayed(score_cfg)(c, X[tr], y[tr], splits, seed) for c in configs)
    best = configs[int(np.argmax(sc))]
    with quiet_fit():
        m = build_pipeline(best, False, len(tr), X.shape[1], seed).fit(X[tr], y[tr])
    return m.predict(X[te]), _wd_score(m, X[te]), cfg_name(best), float(np.max(sc))


def run(sensors=("vnir", "vnir+swir"), ks=(4, 2), primary_options=(True, False)) -> None:
    os.makedirs(OUT, exist_ok=True)
    configs = candidate_configs()
    pred_rows, sel_rows = [], []
    for sensor in sensors:
        for k in ks:
            for primary in primary_options:
                # sensitivity variants run only on the primary sensor
                if sensor != "vnir" and (k != 4 or not primary):
                    continue
                variant = f"{sensor}|k{k}|{'primary47' if primary else 'all51'}"
                md, X, _ = load_potato2021(sensor, k=k, primary=primary)
                y = md.water.to_numpy()
                plants, sess = md.plant_id.to_numpy(), md.session.to_numpy()
                for protocol, sid, tr, te, inner in enumerate_splits(md):
                    if variant != "vnir|k4|primary47" and protocol not in ("Q0", "Q1", "Q2", "Q4"):
                        continue
                    check_split(md, protocol, tr, te)
                    pred, score, cfg, isc = fit_select_predict(X, y, plants, sess, tr, te, inner, SEED, configs)
                    sel_rows.append({"variant": variant, "protocol": protocol, "split_id": sid, "selected": cfg,
                                     "inner_kind": inner, "inner_bacc": isc, "n_train": len(tr), "n_test": len(te)})
                    for i, j in enumerate(te):
                        pred_rows.append({"variant": variant, "protocol": protocol, "split_id": sid,
                                          "sample_id": md.sample_id[j], "plant_id": md.plant_id[j],
                                          "session": int(sess[j]), "cultivar": md.cultivar[j], "y_true": y[j],
                                          "y_pred": pred[i], "score": float(score[i])})
                    print(f"{variant:24} {protocol:4} {sid:22} {cfg:28} bacc={balanced_accuracy_score(y[te], pred):.3f}",
                          flush=True)
                pd.DataFrame(pred_rows).to_csv(OUT / "predictions.csv", index=False)  # checkpoint
                pd.DataFrame(sel_rows).to_csv(OUT / "selection.csv", index=False)
    summarise()


# --------------------------------------------------------------------------
def _auc_within(df):
    a = [roc_auc_score(g.y_true == "drought", g.score) for _, g in df.groupby("session") if g.y_true.nunique() == 2]
    return float(np.mean(a)) if a else np.nan


def summarise() -> None:
    P = pd.read_csv(OUT / "predictions.csv")
    labels = ["control", "drought"]
    rows, paired, conf = [], [], []
    for variant, V in P.groupby("variant"):
        groups = {}
        for protocol, R in V.groupby("protocol"):
            scopes = [("pooled", R)]
            scopes += [(f"S{s}", R[R.session == s]) for s in sorted(R.session.unique())]
            scopes += [(f"cultivar={c}", R[R.cultivar == c]) for c in sorted(R.cultivar.unique())]
            if protocol in ("Q3", "C1"):
                scopes += [(f"split={s}", R[R.split_id == s]) for s in sorted(R.split_id.unique())]
            for scope, Q in scopes:
                if Q.y_true.nunique() < 2:
                    continue
                m = metrics(Q.y_true, Q.y_pred, labels)
                strata = "session" if scope == "pooled" and Q.session.nunique() > 1 else None
                ci = boot_ci(Q, "plant_id", strata, n_boot=N_BOOT, seed=SEED)
                rows.append({"variant": variant, "protocol": protocol, "scope": scope, **m,
                             "ci_plant_lo": ci["lo"], "ci_plant_hi": ci["hi"],
                             "auc_within_session": _auc_within(Q),
                             "share_pred_drought": float((Q.y_pred == "drought").mean()),
                             "share_true_drought": float((Q.y_true == "drought").mean())})
                if scope == "pooled" or scope.startswith("S"):
                    cm = confusion_matrix(Q.y_true, Q.y_pred, labels=labels)
                    conf.append({"variant": variant, "protocol": protocol, "scope": scope,
                                 "true_control_pred_control": cm[0, 0], "true_control_pred_drought": cm[0, 1],
                                 "true_drought_pred_control": cm[1, 0], "true_drought_pred_drought": cm[1, 1]})
            groups[protocol] = R
        for a, b in [("Q2", "Q1"), ("Q1", "Q0"), ("Q4", "Q2"), ("Q4", "Q1"), ("Q2", "Q0w")]:
            if a in groups and b in groups:
                r = paired_boot_diff(groups[a], groups[b], unit="plant_id", strata="session", n_boot=N_BOOT, seed=SEED)
                paired.append({"variant": variant, "contrast": f"{b} - {a}", **r})
        if "Q3" in groups and "Q2" in groups:  # forward vs LOSO on the same target sessions
            for sid, F in groups["Q3"].groupby("split_id"):
                tgt = int(sid.split("->S")[1])
                L = groups["Q2"][groups["Q2"].session == tgt]
                r = paired_boot_diff(F, L, unit="plant_id", n_boot=N_BOOT, seed=SEED)
                paired.append({"variant": variant, "contrast": f"Q2 - Q3 ({sid})", **r})
    pd.DataFrame(rows).to_csv(OUT / "metrics.csv", index=False)
    pd.DataFrame(paired).to_csv(OUT / "paired.csv", index=False)
    pd.DataFrame(conf).to_csv(OUT / "confusion.csv", index=False)
    M = pd.DataFrame(rows)
    show = M[(M.scope == "pooled")][["variant", "protocol", "n", "bacc", "ci_plant_lo", "ci_plant_hi", "macro_f1",
                                     "auc_within_session", "share_pred_drought"]]
    print(show.round(3).to_string(index=False))
    print(pd.DataFrame(paired)[["variant", "contrast", "delta", "lo", "hi"]].round(3).to_string(index=False))


# --------------------------------------------------------------------------
def variance_partition() -> pd.DataFrame:
    """R5: orthogonal decomposition of the Euclidean SS of SNV VNIR signatures (bands z-scored).

    Complete plant x session table (47 x 5): between-plant SS = group (cultivar x treatment) +
    plant within group; within-plant SS = session + session x group + residual (session x plant
    within group). Orthogonal because every plant is observed in every session. Descriptive."""
    md, X, _ = load_potato2021("vnir", k=4, primary=True)
    Z = (X - X.mean(0)) / X.std(0)
    md = md.assign(group=md.cultivar + "_" + md.treatment)
    tot = (Z ** 2).sum()
    gm = {g: Z[md.group == g].mean(0) for g in md.group.unique()}
    pm = {p: Z[md.plant_id == p].mean(0) for p in md.plant_id.unique()}
    sm = {s: Z[md.session == s].mean(0) for s in md.session.unique()}
    gsm = {(g, s): Z[(md.group == g) & (md.session == s)].mean(0) for g in md.group.unique() for s in md.session.unique()}
    ss = dict.fromkeys(["cultivar x treatment group", "plant within group", "session", "session x group", "residual"], 0.0)
    for i, r in enumerate(md.itertuples(index=False)):
        ss["cultivar x treatment group"] += (gm[r.group] ** 2).sum()
        ss["plant within group"] += ((pm[r.plant_id] - gm[r.group]) ** 2).sum()
        ss["session"] += (sm[r.session] ** 2).sum()
        ss["session x group"] += ((gsm[(r.group, r.session)] - gm[r.group] - sm[r.session]) ** 2).sum()
        ss["residual"] += ((Z[i] - pm[r.plant_id] - gsm[(r.group, r.session)] + gm[r.group]) ** 2).sum()
    out = pd.DataFrame({"term": list(ss), "ss": list(ss.values())})
    out["ss_fraction"] = out.ss / tot
    assert abs(out.ss.sum() - tot) / tot < 1e-8, "decomposition is not orthogonal"
    # water alone (descriptive, between plants): SS of water means
    wm = {w: Z[md.water == w].mean(0) for w in md.water.unique()}
    water_ss = sum((wm[w] ** 2).sum() for w in md.water)
    out = pd.concat([out, pd.DataFrame([{"term": "water (part of group; descriptive)", "ss": water_ss,
                                         "ss_fraction": water_ss / tot}])], ignore_index=True)
    out.to_csv(OUT / "variance_partition.csv", index=False)
    return out
