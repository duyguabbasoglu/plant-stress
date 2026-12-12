"""Phase 5 of the consolidation: ranking vs threshold vs calibration under distribution shift.

Why a separate model: the saved predictions of the canonical experiments come from a 15-config
nested grid (SVMs, PLS-DA, PCA-LDA). Their scores are decision values, not probabilities, and the
lettuce runs saved no scores. Calibration therefore needs one probabilistic model with identical
settings everywhere. We use a fixed StandardScaler + L2 logistic regression (C = 0.1, no class
weighting, so predicted probabilities estimate the training prevalence). It is fitted on the
source (training) rows only, with no tuning on any test label. The numbers therefore differ
slightly from the canonical headline accuracies, which remain the reference results.

Rules fixed before running (applied per held-out domain = session, genotype, growout, cultivar
or experiment):
  reversal                AUC < 0.5 and the upper 95 % CI < 0.5
  no ranking              AUC CI includes 0.5 (and not a reversal)
  ranking retained        AUC lower CI > 0.5
  threshold instability   ranking retained and (oracle bacc - bacc at p = 0.5) >= 0.10
  prevalence shift        |share predicted drought - true drought share| >= 0.20
  miscalibration          pooled calibration slope CI excludes 1 or |calibration-in-the-large| > 0.5
Revised 2026-12-10 (independent review): the "prevalence shift" rule above measured a
predicted-positive-rate discrepancy, not a prevalence change, and is renamed accordingly. An ACTUAL
source->target prevalence change (|delta| >= 0.20) and a per-domain calibration-in-the-large offset
(|CITL| > 0.5) are tagged separately; see classify_domain(). Thresholds are unchanged.
The "oracle" threshold maximises balanced accuracy on the test domain's own labels. It is
TARGET-INFORMED, used only to measure how much a threshold change could recover, and is never
reported as a deployable result.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, brier_score_loss, log_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline, make_pipeline
from sklearn.preprocessing import StandardScaler

from plant_stress.utils.common import SEED, TABLES

OUT = TABLES / "calibration"
N_BOOT = 1000
EPS = 1e-6


def prob_model():
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000))


# ------------------------------------------------------------------------------------------
# tasks: (dataset, protocol, X, y01, unit, domain, splits, prep)
# ------------------------------------------------------------------------------------------
def _grouped(y, strat, groups, k=5):
    return list(StratifiedGroupKFold(k, shuffle=True, random_state=SEED).split(np.zeros(len(y)), strat, groups))


def _lodo(dom):
    return [(np.flatnonzero(dom != d), np.flatnonzero(dom == d)) for d in sorted(np.unique(dom))]


def tasks():
    from plant_stress.data.lettuce import load_lettuce
    from plant_stress.data.maize_vib import load_maize
    from plant_stress.data.potato2021 import load_potato2021
    from plant_stress.evaluation.lettuce import MetabolitePrep
    from plant_stress.evaluation.potato_physiology import TRAITS, joined

    T = []
    # Potato-NW (spectra and physiology)
    J, X = joined("vnir")
    y = (J.water_binary == "WD").to_numpy(int)
    sess, plant = J.session.to_numpy(), J.plant_id.astype(str).to_numpy()
    strat = J.water_binary.astype(str).to_numpy() + "_" + sess.astype(str)
    P1 = _grouped(y, strat, plant)
    for name, Z in (("spectra", X), ("physiology", J[list(TRAITS)].to_numpy(float))):
        T.append(("Potato-NW " + name, "P1 plant-grouped", Z, y, plant, sess.astype(str), P1, None))
        T.append(("Potato-NW " + name, "P2 unseen session", Z, y, plant, sess.astype(str), _lodo(sess), None))
    # Potato-CV
    md, X, _ = load_potato2021("vnir", k=4, primary=True)
    y = (md.water == "drought").to_numpy(int)
    plant, sess, cult = md.plant_id.to_numpy(), md.session.astype(str).to_numpy(), md.cultivar.to_numpy()
    T.append(("Potato-CV", "Q1 plant-grouped", X, y, plant, sess, _grouped(y, md.strat.to_numpy(), plant), None))
    T.append(("Potato-CV", "Q2 unseen session", X, y, plant, sess, _lodo(sess), None))
    T.append(("Potato-CV", "C1 unseen cultivar", X, y, plant, cult, _lodo(cult), None))
    # Maize TF (day >= 5) and TF -> DR
    m, X, _ = load_maize("TF", min_day=5)
    y = (m.treatment == "drought").to_numpy(int)
    pot, gen, wk = m.pot.astype(str).to_numpy(), m.genotype.to_numpy(), m.week_block.astype(str).to_numpy()
    strat = gen + "_" + m.treatment.to_numpy()
    T.append(("Maize", "M-P pot-grouped", X, y, pot, wk, _grouped(y, strat, pot), None))
    T.append(("Maize", "M-W unseen week block", X, y, pot, wk, _lodo(wk), None))
    T.append(("Maize", "M-G unseen genotype", X, y, pot, gen, _lodo(gen), None))
    d, Xd, _ = load_maize("DR", min_day=5)
    Xa = np.vstack([X, Xd])
    ya = np.concatenate([y, (d.treatment == "drought").to_numpy(int)])
    unit = np.concatenate([pot, "DR_" + d.pot.astype(str).to_numpy()])
    dom = np.concatenate([np.full(len(y), "TF"), np.full(len(d), "DR")])
    T.append(("Maize", "M-X TF->DR", Xa, ya, unit, dom, [(np.flatnonzero(dom == "TF"), np.flatnonzero(dom == "DR"))], None))
    # Lettuce, DAT 5 + 14
    meta, mods, _ = load_lettuce()
    for mod in ("spectra", "metabolome", "rna"):
        keep = (meta.dat > 0).to_numpy() & (meta.has_omics.to_numpy() if mod != "spectra" else True)
        mm, Z = meta[keep].reset_index(drop=True), mods[mod][keep]
        y = (mm.treatment == "Drought").to_numpy(int)
        exp, plant = mm.exp.astype(str).to_numpy(), mm.plant_id.astype(str).to_numpy()
        prep = MetabolitePrep if mod == "metabolome" else None
        if mod == "spectra":
            T.append(("Lettuce " + mod, "L-R random 5-fold", Z, y, plant, exp, _grouped(y, mm.strat.to_numpy(), plant), prep))
        T.append(("Lettuce " + mod, "L-E unseen growout", Z, y, plant, exp, _lodo(exp), prep))
    return T


# ------------------------------------------------------------------------------------------
# metrics
# ------------------------------------------------------------------------------------------
def cal_slope_intercept(y, p):
    """Calibration slope (logistic regression of y on logit p) and calibration-in-the-large
    (intercept with logit p as a fixed offset)."""
    lp = logit(np.clip(p, EPS, 1 - EPS))
    if len(np.unique(y)) < 2:
        return np.nan, np.nan
    slope = LogisticRegression(C=1e6, max_iter=5000).fit(lp[:, None], y).coef_[0, 0]

    def nll(a):
        return -np.mean(y * np.log(expit(a + lp) + EPS) + (1 - y) * np.log(1 - expit(a + lp) + EPS))

    citl = minimize_scalar(nll, bounds=(-10, 10), method="bounded").x
    return float(slope), float(citl)


def oracle_bacc(y, p):
    """TARGET-INFORMED best balanced accuracy over all thresholds on the test labels."""
    if len(np.unique(y)) < 2:
        return np.nan
    o = np.argsort(-p, kind="stable")
    ps, ys = p[o], y[o]
    tp = np.cumsum(ys)                     # predicted positive = top-i scores
    fp = np.cumsum(1 - ys)
    last = np.r_[ps[1:] != ps[:-1], True]  # only cut between distinct scores
    n1, n0 = ys.sum(), len(ys) - ys.sum()
    b = 0.5 * (tp[last] / n1 + (n0 - fp[last]) / n0)
    return float(max(b.max(), 0.5))


def point_metrics(y, p):
    two = len(np.unique(y)) == 2
    s, c = cal_slope_intercept(y, p)
    return {"n": len(y), "true_prev": y.mean(), "pred_prev_mean_p": p.mean(), "pred_prev_share": (p >= 0.5).mean(),
            "auc": roc_auc_score(y, p) if two else np.nan,
            "bacc_05": balanced_accuracy_score(y, (p >= 0.5).astype(int)) if two else np.nan,
            "oracle_bacc_TARGET_INFORMED": oracle_bacc(y, p),
            "sens_05": ((p >= 0.5) & (y == 1)).sum() / max((y == 1).sum(), 1),
            "spec_05": ((p < 0.5) & (y == 0)).sum() / max((y == 0).sum(), 1),
            "brier": brier_score_loss(y, p), "log_loss": log_loss(y, np.clip(p, EPS, 1 - EPS), labels=[0, 1]),
            "cal_slope": s, "cal_in_the_large": c}


def boot(df, fn, n_boot=N_BOOT, seed=SEED):
    """Cluster bootstrap over units, stratified by domain only when units are nested in domains.

    Correction 2026-12-10: for session/week domains the same plant or pot recurs across domains,
    so units are then resampled whole across all domains (no stratification)."""
    rng = np.random.default_rng(seed)
    if df.groupby("unit").domain.nunique().max() > 1:
        df = df.assign(domain="all")
    groups = {d: g.groupby("unit").indices for d, g in df.groupby("domain")}
    idx_by_dom = {d: (df.index[df.domain == d].to_numpy(), list(u.values())) for d, u in groups.items()}
    vals = []
    for _ in range(n_boot):
        take = []
        for d, (rows, units) in idx_by_dom.items():
            pick = rng.integers(0, len(units), len(units))
            take.extend(rows[np.concatenate([units[i] for i in pick])])
        b = df.loc[take]
        try:
            vals.append(fn(b))
        except ValueError:
            continue
    vals = np.asarray(vals, float)
    return np.nanpercentile(vals, 2.5, axis=0), np.nanpercentile(vals, 97.5, axis=0)


# ------------------------------------------------------------------------------------------
def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    preds = []
    for ds, proto, X, y, unit, dom, splits, prep in tasks():
        p = np.full(len(y), np.nan)
        for tr, te in splits:
            model = prob_model() if prep is None else Pipeline([("prep", prep())] + list(prob_model().steps))
            model.fit(X[tr], y[tr])
            p[te] = model.predict_proba(X[te])[:, 1]
        te_all = np.flatnonzero(~np.isnan(p))
        preds.append(pd.DataFrame({"dataset": ds, "protocol": proto, "unit": unit[te_all], "domain": dom[te_all],
                                   "y": y[te_all], "p": p[te_all]}))
        print(ds, proto, "done", flush=True)
    P = pd.concat(preds, ignore_index=True)
    P.to_csv(OUT / "calibration_predictions.csv", index=False)
    summarise(P)


def summarise(P: pd.DataFrame | None = None) -> pd.DataFrame:
    if P is None:
        P = pd.read_csv(OUT / "calibration_predictions.csv")
    pooled, per_dom, rel = [], [], []
    keys = ["auc", "bacc_05", "brier", "cal_slope", "cal_in_the_large", "oracle_bacc_TARGET_INFORMED"]
    for (ds, proto), g in P.groupby(["dataset", "protocol"], sort=False):
        g = g.reset_index(drop=True)
        m = point_metrics(g.y.to_numpy(), g.p.to_numpy())
        lo, hi = boot(g, lambda b: [point_metrics(b.y.to_numpy(), b.p.to_numpy())[k] for k in keys])
        for k, a, z in zip(keys, lo, hi):
            m[f"{k}_lo"], m[f"{k}_hi"] = a, z
        pooled.append({"dataset": ds, "protocol": proto, **m})
        q = pd.qcut(g.p, 10, duplicates="drop")
        for b_, gb in g.groupby(q, observed=True):
            rel.append({"dataset": ds, "protocol": proto, "bin_mean_p": gb.p.mean(), "obs_freq": gb.y.mean(), "n": len(gb)})
        for d, gd in g.groupby("domain"):
            gd = gd.reset_index(drop=True)
            md = point_metrics(gd.y.to_numpy(), gd.p.to_numpy())
            md["source_prev"], md["source_basis"] = source_prevalence(ds, proto, g, d)
            md["prev_change_source_to_target"] = md["true_prev"] - md["source_prev"]
            md["pred_rate_discrepancy"] = md["pred_prev_share"] - md["true_prev"]
            if len(np.unique(gd.y)) == 2:
                lo, hi = boot(gd, lambda b: [roc_auc_score(b.y, b.p)])
                md["auc_lo"], md["auc_hi"] = lo[0], hi[0]
            per_dom.append({"dataset": ds, "protocol": proto, "domain": d, **md})
    A = pd.DataFrame(pooled)
    D = pd.DataFrame(per_dom)
    D["class"] = D.apply(classify_domain, axis=1)
    A["slope_ci_excludes_1"] = (A.cal_slope_lo > 1) | (A.cal_slope_hi < 1)
    A["citl_offset_gt_0.5"] = A.cal_in_the_large.abs() > 0.5
    A["miscalibrated"] = A.slope_ci_excludes_1 | A["citl_offset_gt_0.5"]
    A["threshold_gap_TARGET_INFORMED"] = A.oracle_bacc_TARGET_INFORMED - A.bacc_05
    A.to_csv(OUT / "calibration_pooled.csv", index=False)
    D.to_csv(OUT / "calibration_per_domain.csv", index=False)
    pd.DataFrame(rel).to_csv(OUT / "reliability_bins.csv", index=False)
    return A


def source_prevalence(ds: str, proto: str, g: pd.DataFrame, d) -> tuple[float, str]:
    """Positive-class prevalence of the training (source) data for target domain ``d``.

    Leave-one-domain-out protocols: rows of the other domains (exact: same rows trained on).
    Grouped-CV protocols: all rows (training folds span every domain, so this is not a domain
    shift). M-X TF->DR: prevalence of the TF training rows (loaded from the TF data)."""
    if "grouped" in proto or "random" in proto:
        return float(g.y.mean()), "all domains (grouped/random CV; source includes this domain)"
    if proto.startswith("M-X"):
        from plant_stress.data.maize_vib import load_maize

        m, _, _ = load_maize("TF", min_day=5)
        return float((m.treatment == "drought").mean()), "TF training rows"
    return float(g.y[g.domain != d].mean()), "other domains (leave-one-domain-out)"


def classify_domain(r) -> str:
    """Per-domain failure tags (revised 2026-12-10 after the independent review). Tags separate:
    ranking (reversal / no ranking / ranking retained), threshold instability (target-informed
    oracle threshold beats 0.5 by >= 0.10), ACTUAL source->target prevalence change (|delta| >= 0.20),
    predicted-positive-rate discrepancy (|share predicted positive - true prevalence| >= 0.20),
    and a calibration-in-the-large offset (|CITL| > 0.5). A predicted-rate discrepancy is not by
    itself evidence of a prevalence shift. Calibration slope is reported, not tagged."""
    if pd.isna(r.get("auc")):
        tags = ["single-class domain (AUC undefined)"]
    elif r.auc_hi < 0.5:
        tags = ["reversal"]
    elif r.auc_lo <= 0.5:
        tags = ["no ranking"]
    else:
        tags = ["ranking retained"]
        if r.oracle_bacc_TARGET_INFORMED - r.bacc_05 >= 0.10:
            tags.append("threshold instability")
    if pd.notna(r.get("source_prev")) and abs(r.true_prev - r.source_prev) >= 0.20:
        tags.append("actual prevalence change")
    if abs(r.pred_prev_share - r.true_prev) >= 0.20:
        tags.append("predicted-positive-rate discrepancy")
    if pd.notna(r.get("cal_in_the_large")) and abs(r.cal_in_the_large) > 0.5:
        tags.append("calibration-in-the-large offset")
    return " + ".join(tags)
