"""v2 shift-decomposition protocols with *nested, source-only* model selection.

Every protocol here is expressed as (train indices, test indices, selection
groups). One generic routine (:func:`run_split`) then

1. selects a model configuration using ONLY the training rows, by
   leave-one-session-out (LOSO) cross-validation over the training sessions
   (falls back to stratified 3-fold when training contains one session);
2. refits the selected configuration on all training rows;
3. predicts the test rows once.

The selected configuration's predictions are the PRIMARY result. Predictions
of every other configuration are also stored, flagged ``exploratory``, so that
target-selected "best" numbers can be reported as supplementary without ever
being confused with the primary estimate.

Protocols (see docs/METHODOLOGY.md)
-----------------------------------------------
S0   naive random image split (diagnostic only)
S0p  putative-plant grouped split (imaging-order proxy; diagnostic only)
S1   same-species leave-one-session-out (nested)
S2   cross-species, shared calendar date present in source training
S2m  S2 with source size matched to S3 (drop one *other* source session)
S3   cross-species, shared date REMOVED from source training + selection
S4   forward temporal extrapolation within species
S5   cross-species full domain (all target sessions)
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from plant_stress.features.preprocessing import SNV
from plant_stress.models.classical import PLSDA
from plant_stress.utils.common import CONFIG

SHARED_DATES = tuple(CONFIG["primary_dataset"]["shared_dates"])
SPECIES = ("annual_sowthistle", "little_mallow")
SHORT = {"annual_sowthistle": "AS", "little_mallow": "LM"}


@contextmanager
def quiet_fit():
    """Silence the expected warnings of small-sample fits (non-converged logistic
    regression, collinear LDA, classes absent from a fold) for the enclosed fit only,
    rather than filtering them for the whole process at import time."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        warnings.simplefilter("ignore", UserWarning)
        warnings.simplefilter("ignore", RuntimeWarning)
        yield


# --------------------------------------------------------------------------
# Candidate configurations (flat list; order = tie-break, simplest first)
# --------------------------------------------------------------------------
def candidate_configs(family_subset: list[str] | None = None) -> list[dict]:
    cfgs = []
    for C in (0.01, 0.1, 1.0):
        cfgs.append({"family": "logreg_l2", "C": C})
    for C in (0.001, 0.01, 0.1):
        cfgs.append({"family": "linear_svm", "C": C})
    for C in (1.0, 10.0, 100.0):
        cfgs.append({"family": "rbf_svm", "C": C})
    for nc in (3, 5, 10):
        cfgs.append({"family": "plsda", "n_components": nc})
    for nc in (5, 10, 20):
        cfgs.append({"family": "lda_pca", "n_components": nc})
    if family_subset:
        cfgs = [c for c in cfgs if c["family"] in family_subset]
    return cfgs


def cfg_name(cfg: dict) -> str:
    return cfg["family"] + "(" + ",".join(f"{k}={v}" for k, v in cfg.items() if k != "family") + ")"


def build_pipeline(cfg: dict, spectral_snv: bool, n_train: int, n_feat: int, seed: int) -> Pipeline:
    """Every fitted step (SNV is stateless; scaler, PCA, classifier are fitted)
    lives inside the pipeline so it is estimated on training rows only."""
    steps = [("snv", SNV())] if spectral_snv else []
    fam = cfg["family"]
    if fam == "plsda":
        steps.append(("clf", PLSDA(n_components=cfg["n_components"])))
        return Pipeline(steps)
    steps.append(("scaler", StandardScaler()))
    if fam == "logreg_l2":
        clf = LogisticRegression(C=cfg["C"], max_iter=5000, class_weight="balanced", random_state=seed)
    elif fam == "linear_svm":
        clf = SVC(kernel="linear", C=cfg["C"], class_weight="balanced", random_state=seed)
    elif fam == "rbf_svm":
        clf = SVC(kernel="rbf", C=cfg["C"], gamma="scale", class_weight="balanced", random_state=seed)
    elif fam == "lda_pca":
        nc = int(max(1, min(cfg["n_components"], n_feat, n_train - 2)))
        steps.append(("pca", PCA(n_components=nc, random_state=0)))
        clf = LinearDiscriminantAnalysis()
    else:  # pragma: no cover
        raise KeyError(fam)
    steps.append(("clf", clf))
    return Pipeline(steps)


# --------------------------------------------------------------------------
# Guards
# --------------------------------------------------------------------------
def assert_disjoint(ids_train, ids_test, what: str = "acquisition") -> None:
    ov = set(map(str, ids_train)) & set(map(str, ids_test))
    if ov:
        raise AssertionError(f"{what.upper()} LEAKAGE: {sorted(ov)[:5]} in train and test")


def assert_date_excluded(train_dates, excluded_date: str) -> None:
    if excluded_date in set(map(str, train_dates)):
        raise AssertionError(f"DATE LEAKAGE: {excluded_date} present in source training")


# --------------------------------------------------------------------------
# Core split runner
# --------------------------------------------------------------------------
def _inner_splits(y: np.ndarray, sessions: np.ndarray, seed: int, naive: bool):
    uniq = np.unique(sessions)
    if naive or len(uniq) < 2:
        k = int(min(3, np.min(np.unique(y, return_counts=True)[1])))
        k = max(k, 2)
        return list(StratifiedKFold(k, shuffle=True, random_state=seed).split(np.zeros(len(y)), y)), "stratified_kfold"
    return [(np.flatnonzero(sessions != s), np.flatnonzero(sessions == s)) for s in uniq], "loso"


def _inner_score(cfg, X, y, splits, spectral_snv, seed) -> float:
    pred = np.empty(len(y), dtype=object)
    covered = np.zeros(len(y), bool)
    for tr, te in splits:
        if len(np.unique(y[tr])) < 2:
            continue
        p = build_pipeline(cfg, spectral_snv, len(tr), X.shape[1], seed)
        with quiet_fit():
            p.fit(X[tr], y[tr])
            pred[te] = p.predict(X[te])
        covered[te] = True
    if not covered.any():
        return -np.inf
    return float(balanced_accuracy_score(y[covered], pred[covered].astype(y.dtype)))


@dataclass
class SplitResult:
    selected: dict
    inner_scores: dict
    inner_scheme: str
    pred_selected: np.ndarray
    pred_all: dict  # cfg_name -> predictions (exploratory)


def run_split(
    X: np.ndarray, y: np.ndarray, sessions: np.ndarray, tr: np.ndarray, te: np.ndarray,
    spectral_snv: bool, seed: int, naive_inner: bool = False, configs: list[dict] | None = None,
    n_jobs: int = -1, keep_all: bool = True,
) -> SplitResult:
    """Select on training rows only, refit, predict test rows once."""
    configs = configs or candidate_configs()
    Xtr, ytr, str_ = X[tr], y[tr], sessions[tr]
    splits, scheme = _inner_splits(ytr, str_, seed, naive_inner)
    scores = Parallel(n_jobs=n_jobs)(
        delayed(_inner_score)(c, Xtr, ytr, splits, spectral_snv, seed) for c in configs
    )
    best = int(np.argmax(scores))  # argmax returns the first maximum -> deterministic tie-break
    preds = {}
    targets = range(len(configs)) if keep_all else [best]

    def _fit_pred(i):
        p = build_pipeline(configs[i], spectral_snv, len(tr), X.shape[1], seed)
        with quiet_fit():
            p.fit(Xtr, ytr)
            return i, p.predict(X[te])

    for i, pr in Parallel(n_jobs=n_jobs)(delayed(_fit_pred)(i) for i in targets):
        preds[cfg_name(configs[i])] = pr
    return SplitResult(
        selected=configs[best], inner_scores={cfg_name(c): s for c, s in zip(configs, scores)},
        inner_scheme=scheme, pred_selected=preds[cfg_name(configs[best])], pred_all=preds,
    )


# --------------------------------------------------------------------------
# Protocol enumeration
# --------------------------------------------------------------------------
@dataclass
class Split:
    protocol: str
    split_id: str
    source: str
    target: str
    tr: np.ndarray
    te: np.ndarray
    naive_inner: bool = False
    target_date: str = ""
    excluded_date: str = ""
    variant: str = ""


def enumerate_splits(md: pd.DataFrame, seed: int, protocols=("S0", "S0p", "S1", "S2", "S2m", "S3", "S4", "S5")) -> list[Split]:
    """Build every train/test index set; guards are applied here AND at run time."""
    out: list[Split] = []
    date = md["session_date"].astype(str).to_numpy()
    sp = md["species"].to_numpy()
    y5 = md["treatment"].to_numpy()

    for s in SPECIES:
        idx = np.flatnonzero(sp == s)
        dates = sorted(np.unique(date[idx]))
        if "S0" in protocols:
            skf = StratifiedKFold(5, shuffle=True, random_state=seed)
            for f, (a, b) in enumerate(skf.split(idx, y5[idx])):
                out.append(Split("S0", f"{SHORT[s]}_fold{f}", s, s, idx[a], idx[b], naive_inner=True))
        if "S0p" in protocols:
            pp = md["putative_plant_id"].to_numpy()[idx]
            sgk = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
            for f, (a, b) in enumerate(sgk.split(idx, y5[idx], pp)):
                assert_disjoint(pp[a], pp[b], "putative_plant")
                out.append(Split("S0p", f"{SHORT[s]}_fold{f}", s, s, idx[a], idx[b], naive_inner=True))
        if "S1" in protocols:
            for d in dates:
                out.append(Split("S1", f"{SHORT[s]}_hold_{d}", s, s, idx[date[idx] != d], idx[date[idx] == d], target_date=d, excluded_date=d))
        if "S4" in protocols:
            for k in range(1, len(dates)):
                trd, nxt = dates[:k], dates[k]
                tr = idx[np.isin(date[idx], trd)]
                out.append(Split("S4", f"{SHORT[s]}_k{k}_next", s, s, tr, idx[date[idx] == nxt], target_date=nxt, variant="next"))
                out.append(Split("S4", f"{SHORT[s]}_k{k}_later", s, s, tr, idx[np.isin(date[idx], dates[k:])], variant="all_later"))

    for s, t in [(SPECIES[0], SPECIES[1]), (SPECIES[1], SPECIES[0])]:
        src, tgt = np.flatnonzero(sp == s), np.flatnonzero(sp == t)
        src_dates = sorted(np.unique(date[src]))
        tag = f"{SHORT[s]}->{SHORT[t]}"
        if "S5" in protocols:
            out.append(Split("S5", f"{tag}_all", s, t, src, tgt))
        for d in SHARED_DATES:
            te = tgt[date[tgt] == d]
            if "S2" in protocols:
                out.append(Split("S2", f"{tag}_{d}", s, t, src, te, target_date=d))
            if "S3" in protocols:
                tr = src[date[src] != d]
                assert_date_excluded(date[tr], d)
                out.append(Split("S3", f"{tag}_{d}", s, t, tr, te, target_date=d, excluded_date=d))
            if "S2m" in protocols:
                for other in src_dates:
                    if other == d:
                        continue
                    tr = src[date[src] != other]
                    out.append(Split("S2m", f"{tag}_{d}_drop{other}", s, t, tr, te, target_date=d, excluded_date=other, variant=f"drop_{other}"))
    return out


def check_split(md: pd.DataFrame, s: Split) -> None:
    sid = md["sample_id"].to_numpy()
    date = md["session_date"].astype(str).to_numpy()
    sp = md["species"].to_numpy()
    assert_disjoint(sid[s.tr], sid[s.te])
    if s.source != s.target:
        assert set(sp[s.tr]) == {s.source} and set(sp[s.te]) == {s.target}, "species mixing"
    if s.excluded_date and s.protocol in ("S1", "S3"):
        assert_date_excluded(date[s.tr], s.excluded_date)
    if s.protocol == "S4":
        assert date[s.tr].max() < date[s.te].min(), "forward split is not forward"


def run_protocols(
    md: pd.DataFrame, X: np.ndarray, rep: str, spectral_snv: bool, tasks=("five_way", "binary"),
    protocols=("S0", "S0p", "S1", "S2", "S2m", "S3", "S4", "S5"), seed: int = 0,
    configs: list[dict] | None = None, log: Callable | None = None, keep_all: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Returns (predictions long table, selection table, exploratory predictions)."""
    splits = enumerate_splits(md, seed, protocols)
    sessions = md["session_date"].astype(str).to_numpy()
    sid = md["sample_id"].to_numpy()
    pred_rows, sel_rows, expl_rows = [], [], []
    for task in tasks:
        y = md["treatment"].to_numpy() if task == "five_way" else md["stress_binary"].to_numpy()
        for s in splits:
            check_split(md, s)
            r = run_split(X, y, sessions, s.tr, s.te, spectral_snv, seed, s.naive_inner, configs, keep_all=keep_all)
            key = dict(rep=rep, task=task, protocol=s.protocol, split_id=s.split_id, source=s.source,
                       target=s.target, target_date=s.target_date, excluded_date=s.excluded_date, variant=s.variant)
            sel_rows.append({**key, "selected": cfg_name(r.selected), "inner_scheme": r.inner_scheme,
                             "inner_bacc": r.inner_scores[cfg_name(r.selected)], "n_train": len(s.tr), "n_test": len(s.te),
                             "train_dates": ";".join(sorted(set(sessions[s.tr])))})
            for i, j in enumerate(s.te):
                pred_rows.append({**key, "sample_id": sid[j], "session_date": sessions[j], "y_true": y[j], "y_pred": r.pred_selected[i]})
            if keep_all:
                for name, pr in r.pred_all.items():
                    expl_rows.append({**key, "config": name, "bacc": balanced_accuracy_score(y[s.te], pr)})
            if log:
                log(f"{rep:>14} {task:8} {s.protocol:4} {s.split_id:32} sel={cfg_name(r.selected):28} "
                    f"inner={r.inner_scores[cfg_name(r.selected)]:.3f} test_bacc={balanced_accuracy_score(y[s.te], r.pred_selected):.3f}")
    return pd.DataFrame(pred_rows), pd.DataFrame(sel_rows), pd.DataFrame(expl_rows)
