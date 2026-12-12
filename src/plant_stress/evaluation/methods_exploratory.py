"""Exploratory narrow method experiments M1-M4 (plan: docs/preregistration/methods_exploratory.md,
frozen before running). All datasets were inspected beforehand: results are EXPLORATORY.

Outputs: outputs/tables/methods_exploratory/{predictions,paired,few_shot}.csv
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from plant_stress.evaluation.stats import paired_boot_diff
from plant_stress.utils.common import SEED, TABLES

OUT = TABLES / "methods_exploratory"
N_BOOT = 2000
TOP_K = 20


def fixed_lr():
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000))


def datasets():
    """Yield (dataset, X_snv, y01, unit, shift-protocols{name: domain array}, in-domain (name, folds, domain))."""
    from plant_stress.data.lettuce import load_lettuce
    from plant_stress.data.maize_vib import load_maize
    from plant_stress.data.potato import load_potato
    from plant_stress.data.potato2021 import load_potato2021

    def grouped(y, strat, units):
        return list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(y)), strat, units))

    md, X, _, _ = load_potato("vnir")
    y = (md.water_binary == "WD").to_numpy(int); u = md.plant_id.astype(str).to_numpy(); s = md.session.astype(str).to_numpy()
    yield "Potato-NW", X, y, u, {"P2 session": s}, ("P1 plant-grouped", grouped(y, md.water_binary.astype(str) + "_" + s, u), s)
    md, X, _ = load_potato2021("vnir", k=4, primary=True)
    y = (md.water == "drought").to_numpy(int); u = md.plant_id.to_numpy(); s = md.session.astype(str).to_numpy()
    yield "Potato-CV", X, y, u, {"Q2 session": s}, ("Q1 plant-grouped", grouped(y, md.strat.to_numpy(), u), s)
    m, X, _ = load_maize("TF", min_day=5)
    y = (m.treatment == "drought").to_numpy(int); u = m.pot.astype(str).to_numpy()
    wk, g = m.week_block.astype(str).to_numpy(), m.genotype.to_numpy()
    yield "Maize", X, y, u, {"M-W week block": wk, "M-G genotype": g}, ("M-P pot-grouped", grouped(y, g + "_" + m.treatment.to_numpy(), u), wk)
    meta, mods, _ = load_lettuce()
    k = (meta.dat > 0).to_numpy()
    mm, X = meta[k].reset_index(drop=True), mods["spectra"][k]
    y = (mm.treatment == "Drought").to_numpy(int); u = mm.plant_id.astype(str).to_numpy(); e = mm.exp.astype(str).to_numpy()
    yield "Lettuce", X, y, u, {"L-E growout": e}, ("L-R plant-grouped", grouped(y, mm.strat.to_numpy(), u), e)


# ---------------- methods ----------------
def m1_derivative(X):
    return savgol_filter(X, 11, 2, deriv=1, axis=1)


def m2_select(X, y, dom):
    """Training-fold-only: bands with the same sign of standardised WD-WW difference in every
    training domain, top-K by minimum |d| across domains."""
    D = []
    for d in np.unique(dom):
        i = dom == d
        a, b = X[i & (y == 1)], X[i & (y == 0)]
        if len(a) < 2 or len(b) < 2:
            continue
        sp = np.sqrt((a.var(0, ddof=1) + b.var(0, ddof=1)) / 2) + 1e-12
        D.append((a.mean(0) - b.mean(0)) / sp)
    D = np.array(D)
    same = (np.sign(D) == np.sign(D[0])).all(0)
    score = np.where(same, np.abs(D).min(0), -np.inf)
    keep = np.argsort(score)[::-1][:TOP_K]
    keep = keep[np.isfinite(score[keep])]
    return keep if len(keep) else np.argsort(np.abs(D).mean(0))[::-1][:TOP_K]


def m3_robust(X, dom):
    Z = np.empty_like(X)
    for d in np.unique(dom):
        i = dom == d
        med = np.median(X[i], 0)
        iqr = np.subtract(*np.percentile(X[i], [75, 25], 0)) + 1e-9
        Z[i] = (X[i] - med) / iqr
    return Z


def predict(method, X, y, tr, te, dom):
    if method == "baseline":
        Z = X
    elif method == "M1 derivative":
        Z = m1_derivative(X)
    elif method == "M3 per-domain robust (unlabelled target)":
        Z = m3_robust(X, dom)
    elif method == "M2 session-consistent bands":
        keep = m2_select(X[tr], y[tr], dom[tr])
        return fixed_lr().fit(X[tr][:, keep], y[tr]).predict(X[te][:, keep])
    return fixed_lr().fit(Z[tr], y[tr]).predict(Z[te])


METHODS = ["baseline", "M1 derivative", "M2 session-consistent bands", "M3 per-domain robust (unlabelled target)"]


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    rows, paired, few = [], [], []
    for ds, X, y, u, shifts, (inname, infolds, indom) in datasets():
        protos = {name: (dom, [(np.flatnonzero(dom != d), np.flatnonzero(dom == d)) for d in sorted(np.unique(dom))])
                  for name, dom in shifts.items()}
        protos[inname] = (indom, infolds)
        for proto, (dom, folds) in protos.items():
            frames = {}
            for meth in METHODS:
                pred = np.full(len(y), -1)
                for tr, te in folds:
                    pred[te] = predict(meth, X, y, tr, te, dom)
                frames[meth] = pd.DataFrame({"sample_id": np.arange(len(y)), "unit": u, "domain": dom,
                                             "y_true": y.astype(str), "y_pred": pred.astype(str)})
                rows.append(frames[meth].assign(dataset=ds, protocol=proto, method=meth))
            for meth in METHODS[1:]:
                d = paired_boot_diff(frames["baseline"], frames[meth], "unit", "domain", n_boot=N_BOOT, seed=SEED)
                paired.append({"dataset": ds, "protocol": proto, "shift": proto != inname, "method": meth,
                               "bacc_baseline": balanced_accuracy_score(y, frames["baseline"].y_pred.astype(int)),
                               "bacc_method": balanced_accuracy_score(y, frames[meth].y_pred.astype(int)),
                               "delta": d["delta"], "lo": d["lo"], "hi": d["hi"]})
                print(paired[-1], flush=True)
            if proto != inname:
                few.extend(m4_few_shot(ds, proto, X, y, u, dom))
    pd.concat(rows).to_csv(OUT / "predictions.csv", index=False)
    pd.DataFrame(paired).to_csv(OUT / "paired.csv", index=False)
    F = pd.DataFrame(few)
    F.to_csv(OUT / "few_shot.csv", index=False)
    s = F.groupby(["dataset", "protocol"]).delta.agg(mean="mean", q025=lambda v: v.quantile(0.025), q975=lambda v: v.quantile(0.975))
    s.to_csv(OUT / "few_shot_summary.csv")


def m4_few_shot(ds, proto, X, y, u, dom, n_rep: int = 20, k: int = 3):
    """Intercept-only recalibration with k labelled units per class from the test domain.
    The baseline and the recalibrated model are scored on the same remaining rows."""
    rng = np.random.default_rng(SEED)
    fits = {}
    for d in np.unique(dom):
        tr, te = np.flatnonzero(dom != d), np.flatnonzero(dom == d)
        m = fixed_lr().fit(X[tr], y[tr])
        fits[d] = (te, m.decision_function(X[te]))
    out = []
    for r in range(n_rep):
        yt, pb, pr = [], [], []
        for d, (te, s) in fits.items():
            ut = u[te]
            shot = []
            for c in (0, 1):
                cu = np.unique(ut[y[te] == c])
                if len(cu) < k + 1:
                    break
                shot.extend(rng.choice(cu, k, replace=False))
            else:
                ins = np.isin(ut, shot)
                thr = (s[ins & (y[te] == 1)].mean() + s[ins & (y[te] == 0)].mean()) / 2
                rest = ~ins
                yt.append(y[te][rest]); pb.append((s[rest] > 0).astype(int)); pr.append((s[rest] > thr).astype(int))
        yt, pb, pr = map(np.concatenate, (yt, pb, pr))
        b0, b1 = balanced_accuracy_score(yt, pb), balanced_accuracy_score(yt, pr)
        out.append({"dataset": ds, "protocol": proto, "repeat": r, "bacc_baseline_same_rows": b0, "bacc_recalibrated": b1, "delta": b1 - b0})
    return out


def resummarise() -> pd.DataFrame:
    """Correction 2026-12-10: recompute paired contrasts from saved predictions with the corrected
    unit-cluster bootstrap (units kept whole across session/week domains). No refit."""
    P = pd.read_csv(OUT / "predictions.csv", dtype={"y_true": str, "y_pred": str})
    rows = []
    for (ds, proto), g in P.groupby(["dataset", "protocol"], sort=False):
        base = g[g.method == "baseline"]
        nested = base.groupby("unit").domain.nunique().max() <= 1
        for meth in METHODS[1:]:
            m = g[g.method == meth]
            d = paired_boot_diff(base, m, "unit", "domain", n_boot=N_BOOT, seed=SEED)
            rows.append({"dataset": ds, "protocol": proto, "method": meth,
                         "bacc_baseline": balanced_accuracy_score(base.y_true, base.y_pred),
                         "bacc_method": balanced_accuracy_score(m.y_true, m.y_pred),
                         "delta": d["delta"], "lo": d["lo"], "hi": d["hi"],
                         "bootstrap": "stratified by domain (units nested)" if nested else "unit-cluster across domains"})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "paired.csv", index=False)
    return R
