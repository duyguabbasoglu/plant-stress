"""Sanity checks for the potato unseen-session collapse (is it a pipeline artifact?).

1. Direction of the water-deficit effect per session at fixed bands
   (Hedges g of WD - WW, raw reflectance and SNV), and its sign consistency.
2. Leave-one-session-out without nested selection: fixed L2 logistic regression and
   PLS-DA(5), on raw reflectance and on SNV, VNIR only. If all variants collapse,
   the collapse is not caused by the selection procedure or by SNV.
3. Within-session control with the same fixed models (should be high).

Output: outputs/tables/potato/potato_sanity_effects.csv, potato_sanity_models.csv
"""

from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from plant_stress.models.classical import PLSDA
from plant_stress.utils.common import POTATO_RAW, TABLES_POTATO

RAW = POTATO_RAW
OUT = TABLES_POTATO


def load_raw():
    meas = pd.read_excel(os.path.join(RAW, "measurements.xlsx"))
    wl = np.asarray(json.load(open(os.path.join(RAW, "bands.json")))["SPECTRAL_BANDS"])[:160]
    rows, specs = [], []
    for k in (1, 2, 3):
        ids = pd.read_csv(os.path.join(RAW, f"imaging{k}", "labels.csv"), header=None, dtype=str)[0].astype(int).to_numpy()
        v = pd.read_csv(os.path.join(RAW, f"imaging{k}", "signatures_vnir.csv"), header=None).to_numpy()
        for pid in np.unique(ids):
            rows.append({"plant_id": pid, "session": k})
            specs.append(v[ids == pid].mean(0))
    md = pd.DataFrame(rows).merge(meas.rename(columns={"Pot": "plant_id"})[["plant_id", "Watering"]], on="plant_id")
    return md, np.asarray(specs), wl


def g(a, b):
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp


def run():
    md, X, wl = load_raw()
    snv = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
    y = md.Watering.to_numpy()
    sess = md.session.to_numpy()
    eff = []
    for nm in (450, 550, 670, 700, 750, 800, 900, 970):
        b = int(np.argmin(abs(wl - nm)))
        for kind, M in (("raw", X), ("snv", snv)):
            for s in (1, 2, 3):
                m = sess == s
                eff.append({"band_nm": round(float(wl[b]), 1), "input": kind, "session": s,
                            "hedges_g_WD_minus_WW": g(M[m & (y == "WD"), b], M[m & (y == "WW"), b])})
    E = pd.DataFrame(eff)
    E.to_csv(os.path.join(OUT, "potato_sanity_effects.csv"), index=False)
    models = {"logreg_C1": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000)),
              "plsda5": lambda: PLSDA(5)}
    res = []
    for kind, M in (("raw", X), ("snv", snv)):
        for mn, mk in models.items():
            for s in (1, 2, 3):
                tr, te = sess != s, sess == s
                p = mk().fit(M[tr], y[tr]).predict(M[te])
                res.append({"input": kind, "model": mn, "protocol": "LOSO", "test_session": s, "bacc": balanced_accuracy_score(y[te], p),
                            "frac_pred_WD": float((p == "WD").mean())})
                idx = np.flatnonzero(te)
                pw = np.empty(len(idx), dtype=object)
                for a, bb in StratifiedKFold(5, shuffle=True, random_state=0).split(idx, y[idx]):
                    pw[bb] = mk().fit(M[idx[a]], y[idx[a]]).predict(M[idx[bb]])
                res.append({"input": kind, "model": mn, "protocol": "within_session_5fold", "test_session": s,
                            "bacc": balanced_accuracy_score(y[idx], pw.astype(str)), "frac_pred_WD": float((pw == "WD").mean())})
    R = pd.DataFrame(res)
    R.to_csv(os.path.join(OUT, "potato_sanity_models.csv"), index=False)
    pd.set_option("display.width", 200)
    print(E.pivot_table(index=["input", "band_nm"], columns="session", values="hedges_g_WD_minus_WW").round(2).to_string())
    print(R.round(3).to_string(index=False))
