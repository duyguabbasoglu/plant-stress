"""Extension E3 — spectra vs transcriptome vs metabolome across independent lettuce growouts.

Plan (frozen before any model was fitted): docs/preregistration/lettuce_multiomics.md.
Protocols: L-R random stratified 5-fold, L-W within-experiment 3-fold, L-E leave-one-experiment-out.
Outputs: outputs/tables/lettuce/
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline

from plant_stress.data.lettuce import RAW, load_lettuce
from plant_stress.evaluation.protocols import build_pipeline, candidate_configs, cfg_name, quiet_fit
from plant_stress.evaluation.stats import metrics
from plant_stress.utils.common import SEED, TABLES

OUT = TABLES / "lettuce"
N_BOOT = 2000


class MetabolitePrep(BaseEstimator, TransformerMixin):
    """log2; drop metabolites with > max_missing missing in the TRAINING rows; impute half the
    training minimum. Fitted on training rows only."""

    def __init__(self, max_missing: float = 0.2):
        self.max_missing = max_missing

    def fit(self, X, y=None):
        L = np.log2(np.asarray(X, float))
        self.keep_ = np.isnan(L).mean(0) <= self.max_missing
        with np.errstate(all="ignore"):
            self.fill_ = np.nanmin(L[:, self.keep_], axis=0) - 1.0  # log2(min/2)
        return self

    def transform(self, X):
        L = np.log2(np.asarray(X, float))[:, self.keep_]
        return np.where(np.isnan(L), self.fill_, L)


def make_model(cfg, modality, n_train, n_feat, seed):
    clf = build_pipeline(cfg, False, n_train, n_feat, seed)
    if modality == "metabolome":
        return Pipeline([("prep", MetabolitePrep())] + list(clf.steps))
    return clf


def _inner(kind, y, strat, exp, seed):
    if kind == "experiment" and len(np.unique(exp)) > 1:
        return [(np.flatnonzero(exp != e), np.flatnonzero(exp == e)) for e in np.unique(exp)]
    k = int(max(2, min(3, np.min(np.unique(y, return_counts=True)[1]))))
    return list(StratifiedKFold(k, shuffle=True, random_state=seed).split(np.zeros(len(y)), y))


def _score(cfg, modality, X, y, splits, seed):
    pred = np.empty(len(y), dtype=object)
    cov = np.zeros(len(y), bool)
    for a, b in splits:
        with quiet_fit():
            pred[b] = make_model(cfg, modality, len(a), X.shape[1], seed).fit(X[a], y[a]).predict(X[b])
        cov[b] = True
    return balanced_accuracy_score(y[cov], pred[cov].astype(str))


def outer_splits(meta: pd.DataFrame, seed: int = SEED):
    n = len(meta)
    strat, exp = meta.strat.to_numpy(), meta.exp.to_numpy()
    y = meta.treatment.to_numpy()
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), strat)):
        yield "L-R", f"fold{f}", tr, te, "random"
    for e in np.unique(exp):
        idx = np.flatnonzero(exp == e)
        for f, (a, b) in enumerate(StratifiedKFold(3, shuffle=True, random_state=seed).split(idx, y[idx])):
            yield "L-W", f"E{e}_fold{f}", idx[a], idx[b], "random"
    for e in np.unique(exp):
        yield "L-E", f"hold_E{e}", np.flatnonzero(exp != e), np.flatnonzero(exp == e), "experiment"


def run_one(meta, X, modality, analysis, configs):
    y, exp = meta.treatment.to_numpy(), meta.exp.to_numpy()
    rows, sel = [], []
    for prot, sid, tr, te, inner in outer_splits(meta):
        assert not set(meta.sample_id.iloc[tr]) & set(meta.sample_id.iloc[te])
        if prot == "L-E":
            assert not set(exp[tr]) & set(exp[te]), "EXPERIMENT LEAKAGE"
        splits = _inner(inner, y[tr], meta.strat.to_numpy()[tr], exp[tr], SEED)
        sc = Parallel(n_jobs=-1)(delayed(_score)(c, modality, X[tr], y[tr], splits, SEED) for c in configs)
        best = configs[int(np.argmax(sc))]
        with quiet_fit():
            pred = make_model(best, modality, len(tr), X.shape[1], SEED).fit(X[tr], y[tr]).predict(X[te])
        sel.append({"analysis": analysis, "modality": modality, "protocol": prot, "split_id": sid,
                    "selected": cfg_name(best), "inner_bacc": float(np.max(sc))})
        for i, j in enumerate(te):
            rows.append({"analysis": analysis, "modality": modality, "protocol": prot, "split_id": sid,
                         "sample_id": meta.sample_id.iloc[j], "plant_id": meta.sample_id.iloc[j], "exp": int(exp[j]),
                         "dat": int(meta.dat.iloc[j]), "y_true": y[j], "y_pred": pred[i]})
        print(f"{analysis:10} {modality:10} {prot:4} {sid:10} {cfg_name(best):26} "
              f"bacc={balanced_accuracy_score(y[te], pred):.3f}", flush=True)
    return rows, sel


def _boot_paired(A, B, C=None, D=None, n_boot=N_BOOT, seed=SEED):
    """Bootstrap over plants stratified by experiment. Returns point and CI of
    [bacc(A)-bacc(B)] or, if C,D given, [bacc(A)-bacc(B)] - [bacc(C)-bacc(D)] (all on identical rows)."""
    frames = [f.set_index("sample_id").sort_index() for f in (A, B) + ((C, D) if C is not None else ())]
    for f in frames[1:]:
        assert f.index.equals(frames[0].index)
    yt = frames[0].y_true.to_numpy()
    preds = [f.y_pred.to_numpy() for f in frames]
    ex = frames[0].exp.to_numpy()
    rng = np.random.default_rng(seed)

    def stat(i):
        b = [balanced_accuracy_score(yt[i], p[i]) for p in preds]
        return b[0] - b[1] if len(b) == 2 else (b[0] - b[1]) - (b[2] - b[3])

    full = np.arange(len(yt))
    vals = []
    for _ in range(n_boot):
        i = np.concatenate([rng.choice(np.flatnonzero(ex == e), (ex == e).sum()) for e in np.unique(ex)])
        if len(np.unique(yt[i])) == 2:
            vals.append(stat(i))
    return {"delta": stat(full), "lo": float(np.percentile(vals, 2.5)), "hi": float(np.percentile(vals, 97.5))}


def _boot_ci(Q, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    yt, yp, ex = Q.y_true.to_numpy(), Q.y_pred.to_numpy(), Q.exp.to_numpy()
    v = []
    for _ in range(n_boot):
        i = np.concatenate([rng.choice(np.flatnonzero(ex == e), (ex == e).sum()) for e in np.unique(ex)])
        if len(np.unique(yt[i])) == 2:
            v.append(balanced_accuracy_score(yt[i], yp[i]))
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    meta, mods, _ = load_lettuce()
    configs = candidate_configs()
    allrows, allsel = [], []
    main = (meta.dat > 0) & meta.has_omics
    m1 = meta[main].reset_index(drop=True)
    for modality in ("spectra", "metabolome", "rna"):
        r, s = run_one(m1, mods[modality][main.to_numpy()], modality, "L1L2_DAT5_14", configs)
        allrows += r; allsel += s
    m0 = meta[meta.dat == 0].reset_index(drop=True)
    r, s = run_one(m0, mods["spectra"][(meta.dat == 0).to_numpy()], "spectra", "L3_DAT0", configs)
    allrows += r; allsel += s
    P = pd.DataFrame(allrows)
    P.to_csv(OUT / "predictions.csv", index=False)
    pd.DataFrame(allsel).to_csv(OUT / "selection.csv", index=False)
    summarise()


def summarise() -> None:
    P = pd.read_csv(OUT / "predictions.csv")
    rows, conf = [], []
    for (an, mod, prot), R in P.groupby(["analysis", "modality", "protocol"]):
        scopes = [("pooled", R)] + [(f"E{e}", R[R.exp == e]) for e in sorted(R.exp.unique())] + \
                 [(f"DAT{d}", R[R.dat == d]) for d in sorted(R.dat.unique())]
        for scope, Q in scopes:
            m = metrics(Q.y_true, Q.y_pred, ["Control", "Drought"])
            lo, hi = _boot_ci(Q) if scope == "pooled" else (np.nan, np.nan)
            rows.append({"analysis": an, "modality": mod, "protocol": prot, "scope": scope, **m, "ci_lo": lo, "ci_hi": hi,
                         "share_pred_drought": float((Q.y_pred == "Drought").mean())})
            cm = confusion_matrix(Q.y_true, Q.y_pred, labels=["Control", "Drought"])
            conf.append({"analysis": an, "modality": mod, "protocol": prot, "scope": scope, "CC": cm[0, 0],
                         "CD": cm[0, 1], "DC": cm[1, 0], "DD": cm[1, 1]})
    M = pd.DataFrame(rows)
    M.to_csv(OUT / "metrics.csv", index=False)
    pd.DataFrame(conf).to_csv(OUT / "confusion.csv", index=False)
    A = P[P.analysis == "L1L2_DAT5_14"]
    g = {(m, p): A[(A.modality == m) & (A.protocol == p)] for m in A.modality.unique() for p in A.protocol.unique()}
    pc = []
    for m in ("spectra", "metabolome", "rna"):
        pc.append({"contrast": f"{m}: random - experiment-held-out", **_boot_paired(g[(m, "L-R")], g[(m, "L-E")])})
        pc.append({"contrast": f"{m}: within-experiment - experiment-held-out", **_boot_paired(g[(m, "L-W")], g[(m, "L-E")])})
    for o in ("metabolome", "rna"):
        pc.append({"contrast": f"[spectra loss] - [{o} loss], random vs held-out",
                   **_boot_paired(g[("spectra", "L-R")], g[("spectra", "L-E")], g[(o, "L-R")], g[(o, "L-E")])})
        pc.append({"contrast": f"{o} - spectra, experiment-held-out", **_boot_paired(g[(o, "L-E")], g[("spectra", "L-E")])})
    pd.DataFrame(pc).to_csv(OUT / "paired.csv", index=False)
    print(M[M.scope == "pooled"][["analysis", "modality", "protocol", "n", "bacc", "ci_lo", "ci_hi", "macro_f1"]]
          .round(3).to_string(index=False))
    print(M[M.scope.str.startswith("E") & (M.analysis == "L1L2_DAT5_14")][["modality", "protocol", "scope", "n", "bacc"]]
          .round(3).to_string(index=False))
    print(pd.DataFrame(pc).round(3).to_string(index=False))


def posthoc_bank_confound() -> pd.DataFrame:
    """POST-HOC (not in the frozen plan; computed after the DAT 0 negative control failed).

    The spectra tab records which imaging/chamber banks contributed to each plant's median
    spectrum (``B_levels``). Cross-tabulates bank sets against treatment per experiment and time
    point, and summarises how well the bank set alone separates the treatments (the share of
    plants whose bank set occurs in only one treatment within the same experiment × DAT cell)."""
    S = pd.read_excel(RAW / "mmc4.xlsx", "HSI_Reflectance_Spectra_Median")[["sample_id", "Exp", "DAT", "B_levels"]]
    S = S.assign(treatment=S.sample_id.str.split("_").str[3], dat=S.DAT.str.replace("DAT_", "").astype(int))
    S["has_B4"] = S.B_levels.str.contains("B4")
    T = (S.groupby(["Exp", "dat", "B_levels", "treatment"]).size().unstack("treatment", fill_value=0)
         .reset_index().rename_axis(columns=None))
    T.to_csv(OUT / "posthoc_bank_by_treatment.csv", index=False)
    rows = []
    for (e, d), C in T.groupby(["Exp", "dat"]):
        pure = C[(C.Control == 0) | (C.Drought == 0)]
        n = C[["Control", "Drought"]].to_numpy().sum()
        sub = S[(S.Exp == e) & (S.dat == d)]
        rows.append({"exp": e, "dat": d, "n": int(n),
                     "share_in_treatment_pure_bank_set": float(pure[["Control", "Drought"]].to_numpy().sum() / n),
                     "B4_share_control": float(sub[sub.treatment == "Control"].has_B4.mean()),
                     "B4_share_drought": float(sub[sub.treatment == "Drought"].has_B4.mean())})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "posthoc_bank_confound_summary.csv", index=False)
    return R

