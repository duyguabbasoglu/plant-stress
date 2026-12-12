"""Extension E1 — physiological targets in the potato dataset.

Analysis plan (frozen before execution, exploratory w.r.t. the dataset):
``docs/preregistration/potato_physiology.md``.

The potato record publishes, for every plant and session, stomatal conductance
(``gsw_DAI_*``), net photosynthesis (``Photo_DAI_*``) and PSII operating efficiency
(``PhiPS2_DAI_*``), measured on the same plants and in the same sessions as the spectra.
They separate three explanations of the unseen-session collapse: acquisition shift,
label validity, and threshold/calibration shift.

H1  per-session WD-WW effect on physiology (Hedges g, within-nematode-cell permutation)
H2  physiology-only classification of the water label (P0w, P1, P2; fixed logistic model)
H3  spectral regression of log gsw / Photo / PhiPS2 (P0, P1, P2, P4; nested PLS selection)
H4  within-held-out-session AUC of the spectral classifier vs predicted gsw (P2)
H5  transductive per-session centering before P2 classification (labelled transductive)

Unit of replication: plant (70). All CIs are plant-cluster bootstraps.
Outputs: outputs/tables/potato_physiology/*.csv
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from plant_stress.data.potato import DAI, load_potato
from plant_stress.evaluation.potato import check_potato_split, inner_splits
from plant_stress.evaluation.protocols import build_pipeline, candidate_configs, cfg_name, quiet_fit
from plant_stress.evaluation.stats import paired_boot_diff
from plant_stress.utils.common import POTATO_RAW, SEED, TABLES

OUT = TABLES / "potato_physiology"
TRAITS = ("log_gsw", "Photo", "PhiPS2")
PLS_GRID = (2, 3, 5, 8, 10)
GSW_FLOOR = 0.005  # mol m-2 s-1, below the smallest positive observed value (0.0075)
N_BOOT = 2000


# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
def load_physiology() -> pd.DataFrame:
    """Long table: one row per plant x session with same-session physiology."""
    m = pd.read_excel(os.path.join(POTATO_RAW, "measurements.xlsx"))
    cols = {  # the spreadsheet is inconsistent: Photo_DAI10 but Photo_DAI_40
        1: {"gsw": "gsw_DAI_10", "Photo": "Photo_DAI10", "PhiPS2": "PhiPS2_DAI_10", "Height": "Height_DAI10"},
        2: {"gsw": "gsw_DAI_40", "Photo": "Photo_DAI_40", "PhiPS2": "PhiPS2_DAI_40", "Height": "Height_DAI40"},
        3: {"gsw": "gsw_DAI_70", "Photo": "Photo_DAI_70", "PhiPS2": "PhiPS2_DAI_70", "Height": "Height_DAI70"},
    }
    rows = []
    for k, c in cols.items():
        d = m[["Pot", "Watering", "Nematode", "Inoculum"] + list(c.values())].rename(columns={v: n for n, v in c.items()})
        d["session"] = k
        rows.append(d)
    L = pd.concat(rows, ignore_index=True).rename(columns={"Pot": "plant_id"})
    L["plant_id"] = L.plant_id.astype(int)
    # Deviation D1 (docs/preregistration/potato_physiology.md): 2/210 gsw values are negative
    # (instrument noise around zero); they are clipped to GSW_FLOOR before the log.
    L["gsw_clipped"] = L.gsw <= 0
    L["log_gsw"] = np.log(L.gsw.clip(lower=GSW_FLOOR))
    L["nem_cell"] = L.Nematode.astype(str) + "_" + L.Inoculum.astype(str)
    return L


def joined(sensor: str = "vnir"):
    """Spectra (load_potato row order) joined with same-session physiology."""
    md, X, bands, _ = load_potato(sensor)
    P = load_physiology()
    J = md.merge(P[["plant_id", "session", "nem_cell", *TRAITS, "gsw", "Height"]], on=["plant_id", "session"],
                 how="left", validate="one_to_one")
    assert len(J) == len(md) == 210 and J[list(TRAITS)].notna().all().all()
    assert (J.plant_id.to_numpy() == md.plant_id.to_numpy()).all()
    return J, X


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def hedges_g(a, b) -> float:
    a, b = np.asarray(a, float), np.asarray(b, float)
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    J = 1 - 3 / (4 * (len(a) + len(b)) - 9)
    return float(J * (a.mean() - b.mean()) / sp)


def perm_within_cells(values, labels, cells, n_perm: int, seed: int) -> float:
    """Two-sided permutation p for mean(WD) - mean(WW), labels permuted within cells."""
    rng = np.random.default_rng(seed)
    v, lab, cells = np.asarray(values, float), np.asarray(labels), np.asarray(cells)
    obs = v[lab == "WD"].mean() - v[lab == "WW"].mean()
    idx = [np.flatnonzero(cells == c) for c in np.unique(cells)]
    cnt = 0
    for _ in range(n_perm):
        p = lab.copy()
        for i in idx:
            p[i] = rng.permutation(lab[i])
        cnt += abs(v[p == "WD"].mean() - v[p == "WW"].mean()) >= abs(obs) - 1e-12
    return (1 + cnt) / (1 + n_perm)


def holm(p) -> np.ndarray:
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


def cluster_boot(df: pd.DataFrame, fn, n_boot: int = N_BOOT, seed: int = SEED, strata: str | None = None):
    """Percentile CI of fn(df_resampled), plants resampled with all their rows (within strata)."""
    rng = np.random.default_rng(seed)
    groups = {}
    # Correction 2026-12-10: plants recur across sessions, so stratifying by session would resample
    # the same plant independently per session. Stratify only if plants are nested in the strata.
    if strata and df.groupby("plant_id")[strata].nunique().max() > 1:
        strata = None
    keys = df[strata].to_numpy() if strata else np.zeros(len(df), int)
    for st in np.unique(keys):
        sub = df[keys == st]
        groups[st] = {p: sub.index[sub.plant_id.to_numpy() == p].to_numpy() for p in np.unique(sub.plant_id)}
    vals = []
    for _ in range(n_boot):
        idx = []
        for g in groups.values():
            pl = list(g)
            for p in rng.choice(pl, size=len(pl), replace=True):
                idx.append(g[p])
        try:
            v = fn(df.loc[np.concatenate(idx)])
        except ValueError:
            continue
        if np.isfinite(v):
            vals.append(v)
    if not vals:
        return np.nan, np.nan
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def within_session_spearman(df: pd.DataFrame) -> float:
    r = [spearmanr(g.y_true, g.y_pred).statistic for _, g in df.groupby("session") if len(g) > 2]
    return float(np.mean(r))


def r2(df: pd.DataFrame) -> float:
    y, p = df.y_true.to_numpy(), df.y_pred.to_numpy()
    return float(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())


def rmse(df: pd.DataFrame) -> float:
    return float(np.sqrt(((df.y_true - df.y_pred) ** 2).mean()))


def mean_session_auc(df: pd.DataFrame, score: str = "score") -> float:
    """Mean over sessions of AUC(WD positive) for a score where larger = more WD-like."""
    a = [roc_auc_score(g.y_true == "WD", g[score]) for _, g in df.groupby("session") if g.y_true.nunique() == 2]
    return float(np.mean(a))


def bacc_df(df: pd.DataFrame) -> float:
    return float(balanced_accuracy_score(df.y_true, df.y_pred))


# --------------------------------------------------------------------------
# splits (identical folds to evaluation/potato.py)
# --------------------------------------------------------------------------
def outer_splits(J: pd.DataFrame, seed: int = SEED):
    plants, sess = J.plant_id.to_numpy(), J.session.to_numpy()
    y10 = J.treatment10.to_numpy()
    n = len(J)
    out = []
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), y10)):
        out.append(("P0", f"fold{f}", tr, te, "random"))
    for s in (1, 2, 3):
        idx = np.flatnonzero(sess == s)
        for f, (a, b) in enumerate(StratifiedKFold(7, shuffle=True, random_state=seed).split(idx, y10[idx])):
            out.append(("P0w", f"DAI{DAI[s]}_fold{f}", idx[a], idx[b], "random"))
    pf = list(StratifiedGroupKFold(7, shuffle=True, random_state=seed).split(np.zeros(n), y10, plants))
    for f, (tr, te) in enumerate(pf):
        out.append(("P1", f"fold{f}", tr, te, "plant"))
    for s in (1, 2, 3):
        out.append(("P2", f"hold_DAI{DAI[s]}", np.flatnonzero(sess != s), np.flatnonzero(sess == s), "session"))
    for s in (1, 2, 3):
        for f, (_, te_p) in enumerate(pf):
            hold = set(plants[te_p])
            tr = np.flatnonzero((sess != s) & ~np.isin(plants, list(hold)))
            te = np.flatnonzero((sess == s) & np.isin(plants, list(hold)))
            out.append(("P4", f"hold_DAI{DAI[s]}_fold{f}", tr, te, "plant_session"))
    for p, sid, tr, te, _ in out:
        check_potato_split(J, p, tr, te)
    return out


# --------------------------------------------------------------------------
# H1
# --------------------------------------------------------------------------
def h1_label_validity(J: pd.DataFrame, n_perm: int = 9999) -> pd.DataFrame:
    rows = []
    for trait in (*TRAITS, "Height"):
        for s in (1, 2, 3):
            d = J[J.session == s]
            wd, ww = d[d.water_binary == "WD"][trait], d[d.water_binary == "WW"][trait]
            row = {"trait": trait, "session": s, "dai": DAI[s], "n_WD": len(wd), "n_WW": len(ww),
                   "mean_WD": wd.mean(), "mean_WW": ww.mean(), "sd_WD": wd.std(), "sd_WW": ww.std(),
                   "hedges_g_WD_minus_WW": hedges_g(wd, ww)}
            if trait != "Height":
                row["p_perm"] = perm_within_cells(d[trait], d.water_binary, d.nem_cell, n_perm, SEED + s)
            rows.append(row)
    R = pd.DataFrame(rows)
    m = R.trait != "Height"
    R.loc[m, "p_holm"] = holm(R.loc[m, "p_perm"])
    R["n_perm"] = np.where(m, n_perm, 0)
    # overlap diagnostic: is WD in a later session more 'stressed' than WW in an earlier one?
    return R


# --------------------------------------------------------------------------
# H2
# --------------------------------------------------------------------------
def h2_physiology_classification(J: pd.DataFrame, splits) -> pd.DataFrame:
    F = J[list(TRAITS)].to_numpy(float)
    y = J.water_binary.to_numpy()
    rows = []
    for p, sid, tr, te, _ in splits:
        if p not in ("P0w", "P1", "P2"):
            continue
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"))
        m.fit(F[tr], y[tr])
        pred, dec = m.predict(F[te]), m.decision_function(F[te])
        wd_sign = 1 if m.classes_[1] == "WD" else -1
        for i, j in enumerate(te):
            rows.append({"protocol": p, "split_id": sid, "sample_id": J.sample_id[j], "plant_id": int(J.plant_id[j]),
                         "session": int(J.session[j]), "y_true": y[j], "y_pred": pred[i], "score": wd_sign * dec[i]})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# H3
# --------------------------------------------------------------------------
def _pls(nc, n_train, n_feat):
    return make_pipeline(StandardScaler(), PLSRegression(n_components=int(max(1, min(nc, n_train - 2, n_feat))), scale=False))


def _select_pls(X, t, y_strat, plants, sessions, inner_kind, seed):
    splits = inner_splits(inner_kind, y_strat, plants, sessions, seed)
    best, best_sc = PLS_GRID[0], -np.inf
    for nc in PLS_GRID:
        pred = np.full(len(t), np.nan)
        for a, b in splits:
            with quiet_fit():
                pred[b] = _pls(nc, len(a), X.shape[1]).fit(X[a], t[a]).predict(X[b]).ravel()
        cov = ~np.isnan(pred)
        sc = -np.mean((t[cov] - pred[cov]) ** 2)
        if sc > best_sc + 1e-12:
            best, best_sc = nc, sc
    return best


def h3_spectral_regression(J: pd.DataFrame, X: np.ndarray, splits) -> pd.DataFrame:
    plants, sess = J.plant_id.to_numpy(), J.session.to_numpy()
    y_strat = J.treatment10.to_numpy()
    rows = []
    for trait in TRAITS:
        t = J[trait].to_numpy(float)
        for p, sid, tr, te, inner in splits:
            if p not in ("P0", "P1", "P2", "P4"):
                continue
            nc = _select_pls(X[tr], t[tr], y_strat[tr], plants[tr], sess[tr], inner, SEED)
            with quiet_fit():
                pred = _pls(nc, len(tr), X.shape[1]).fit(X[tr], t[tr]).predict(X[te]).ravel()
            for i, j in enumerate(te):
                rows.append({"trait": trait, "protocol": p, "split_id": sid, "n_components": nc,
                             "sample_id": J.sample_id[j], "plant_id": int(plants[j]), "session": int(sess[j]),
                             "water": J.water_binary[j], "y_true": t[j], "y_pred": pred[i]})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# H4 / H5: spectral water classifier under P2 with decision scores
# --------------------------------------------------------------------------
def _p2_classifier_scores(J, X, transductive_center: bool) -> pd.DataFrame:
    y = J.water_binary.to_numpy()
    plants, sess = J.plant_id.to_numpy(), J.session.to_numpy()
    Xc = X.copy()
    if transductive_center:  # unlabeled per-session mean removal (uses the target session's rows, no labels)
        for s in np.unique(sess):
            Xc[sess == s] -= X[sess == s].mean(0)
    configs = candidate_configs()
    rows = []
    for s in (1, 2, 3):
        tr, te = np.flatnonzero(sess != s), np.flatnonzero(sess == s)
        inner = inner_splits("session", y[tr], plants[tr], sess[tr], SEED)
        scores = []
        for c in configs:
            pr = np.empty(len(tr), dtype=object)
            for a, b in inner:
                with quiet_fit():
                    pr[b] = build_pipeline(c, False, len(a), X.shape[1], SEED).fit(Xc[tr][a], y[tr][a]).predict(Xc[tr][b])
            scores.append(balanced_accuracy_score(y[tr], pr.astype(str)))
        best = configs[int(np.argmax(scores))]
        with quiet_fit():
            m = build_pipeline(best, False, len(tr), X.shape[1], SEED).fit(Xc[tr], y[tr])
        pred = m.predict(Xc[te])
        dec = np.asarray(m.decision_function(Xc[te]))
        classes = list(m.classes_) if hasattr(m, "classes_") else list(m[-1].classes_)
        if dec.ndim == 2:  # PLS-DA: two columns
            score = dec[:, classes.index("WD")] - dec[:, classes.index("WW")]
        else:
            score = dec if classes[1] == "WD" else -dec
        for i, j in enumerate(te):
            rows.append({"sample_id": J.sample_id[j], "plant_id": int(plants[j]), "session": int(sess[j]),
                         "y_true": y[j], "y_pred": pred[i], "score": float(score[i]), "selected": cfg_name(best),
                         "variant": "transductive_session_centering" if transductive_center else "inductive"})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# summaries
# --------------------------------------------------------------------------
def summarise_classification(P: pd.DataFrame, label: str) -> list[dict]:
    rows = []
    for prot, R in P.groupby("protocol"):
        for scope, Q in [("pooled", R)] + [(f"DAI{DAI[s]}", R[R.session == s]) for s in (1, 2, 3)]:
            if Q.empty:
                continue
            strata = "session" if scope == "pooled" else None
            lo, hi = cluster_boot(Q, bacc_df, strata=strata)
            row = {"analysis": label, "protocol": prot, "scope": scope, "n": len(Q), "bacc": bacc_df(Q),
                   "ci_lo": lo, "ci_hi": hi}
            if "score" in Q:
                row["auc_mean_within_session"] = mean_session_auc(Q)
                row["auc_lo"], row["auc_hi"] = cluster_boot(Q, mean_session_auc, strata="session")
            rows.append(row)
    return rows


def summarise_regression(R: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (trait, prot), Q in R.groupby(["trait", "protocol"]):
        lo_r, hi_r = cluster_boot(Q, r2, strata="session")
        lo_s, hi_s = cluster_boot(Q, within_session_spearman, strata="session")
        rows.append({"trait": trait, "protocol": prot, "n": len(Q), "r2_pooled": r2(Q), "r2_lo": lo_r, "r2_hi": hi_r,
                     "rmse": rmse(Q), "spearman_within_session": within_session_spearman(Q),
                     "spearman_lo": lo_s, "spearman_hi": hi_s,
                     "pls_components_median": float(Q.drop_duplicates("split_id").n_components.median())})
    return pd.DataFrame(rows)


def paired_auc(a: pd.DataFrame, b: pd.DataFrame, n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """Paired plant-cluster bootstrap of mean-within-session AUC(b) - AUC(a) on identical rows."""
    A = a.set_index("sample_id").sort_index()
    B = b.set_index("sample_id").sort_index()
    assert A.index.equals(B.index) and (A.y_true == B.y_true).all()
    D = A[["plant_id", "session", "y_true"]].copy()
    D["sa"], D["sb"] = A.score, B.score
    D = D.reset_index(drop=True)

    def diff(df):
        return mean_session_auc(df, "sb") - mean_session_auc(df, "sa")

    lo, hi = cluster_boot(D, diff, n_boot=n_boot, seed=seed, strata="session")
    return {"delta": diff(D), "lo": lo, "hi": hi}


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    J, X = joined("vnir")
    splits = outer_splits(J)

    H1 = h1_label_validity(J)
    H1.to_csv(OUT / "h1_label_validity.csv", index=False)
    print(H1.round(4).to_string(index=False), flush=True)

    H2 = h2_physiology_classification(J, splits)
    H2.to_csv(OUT / "h2_physiology_predictions.csv", index=False)

    H3 = h3_spectral_regression(J, X, splits)
    H3.to_csv(OUT / "h3_regression_predictions.csv", index=False)
    S3 = summarise_regression(H3)
    S3.to_csv(OUT / "h3_regression_metrics.csv", index=False)
    print(S3.round(3).to_string(index=False), flush=True)

    C_ind = _p2_classifier_scores(J, X, transductive_center=False)
    C_tra = _p2_classifier_scores(J, X, transductive_center=True)
    G = H3[(H3.trait == "log_gsw") & (H3.protocol == "P2")].copy()
    G["y_true"] = G.water
    G["score"] = -G.y_pred  # lower predicted conductance -> more WD-like
    C_ind.assign(protocol="P2").to_csv(OUT / "h4_p2_classifier_scores.csv", index=False)
    C_tra.assign(protocol="P2").to_csv(OUT / "h5_p2_transductive_scores.csv", index=False)

    rows = summarise_classification(H2, "H2_physiology_only_logreg")
    rows += summarise_classification(C_ind.assign(protocol="P2"), "H4_spectral_classifier_inductive")
    rows += summarise_classification(C_tra.assign(protocol="P2"), "H5_spectral_classifier_TRANSDUCTIVE_centering")
    gauc = {"analysis": "H4_predicted_log_gsw_score", "protocol": "P2", "scope": "pooled", "n": len(G),
            "auc_mean_within_session": mean_session_auc(G)}
    gauc["auc_lo"], gauc["auc_hi"] = cluster_boot(G, mean_session_auc, strata="session")
    rows.append(gauc)
    for s in (1, 2, 3):
        g = G[G.session == s]
        rows.append({"analysis": "H4_predicted_log_gsw_score", "protocol": "P2", "scope": f"DAI{DAI[s]}", "n": len(g),
                     "auc_mean_within_session": roc_auc_score(g.y_true == "WD", g.score)})
    for s in (1, 2, 3):  # per-session AUC for classifiers
        for lab, C in (("H4_spectral_classifier_inductive", C_ind), ("H5_spectral_classifier_TRANSDUCTIVE_centering", C_tra)):
            g = C[C.session == s]
            for r in rows:
                if r["analysis"] == lab and r["scope"] == f"DAI{DAI[s]}":
                    r["auc_mean_within_session"] = roc_auc_score(g.y_true == "WD", g.score)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "h2_h4_h5_classification_metrics.csv", index=False)
    print(S.round(3).to_string(index=False), flush=True)

    pa = [{"contrast": "AUC(pred log gsw) - AUC(spectral classifier), P2", **paired_auc(C_ind, G)},
          {"contrast": "AUC(transductive) - AUC(inductive classifier), P2", **paired_auc(C_ind, C_tra)}]
    pb = paired_boot_diff(C_ind, C_tra, unit="plant_id", strata="session", n_boot=N_BOOT, seed=SEED)
    pa.append({"contrast": "bacc(transductive) - bacc(inductive classifier), P2", **{k: pb[k] for k in ("delta", "lo", "hi")}})
    PA = pd.DataFrame(pa)
    PA.to_csv(OUT / "paired_contrasts.csv", index=False)
    print(PA.round(3).to_string(index=False), flush=True)


# --------------------------------------------------------------------------
# POST-HOC (not in the frozen plan; added after H1-H5 results were seen)
# --------------------------------------------------------------------------
def posthoc_direction_stability(n_boot: int = N_BOOT) -> pd.DataFrame:
    """Is the spectral direction of the water effect the same in every session?

    For each session: d_s = mean SNV spectrum(WD) - mean SNV spectrum(WW) (VNIR), and
    r_s = per-band Pearson correlation of the SNV spectrum with same-session log gsw.
    Reports the cosine similarity of d_s (and of r_s) between session pairs with a
    plant-cluster bootstrap CI (plants resampled within session). Physiology is stable in
    sign across sessions (H1), so a low or negative spectral cosine means the *spectral
    expression* of the same physiological contrast changes between sessions.
    Exploratory: chosen after seeing the inverted DAI10 AUC in H4.
    """
    J, X = joined("vnir")
    sess, y, g = J.session.to_numpy(), J.water_binary.to_numpy(), J.log_gsw.to_numpy()
    rng = np.random.default_rng(SEED)

    def dirs(idx_by_s):
        D, R = {}, {}
        for s, idx in idx_by_s.items():
            Xs, ys, gs = X[idx], y[idx], g[idx]
            D[s] = Xs[ys == "WD"].mean(0) - Xs[ys == "WW"].mean(0)
            Xc, gc = Xs - Xs.mean(0), gs - gs.mean()
            R[s] = (Xc * gc[:, None]).sum(0) / np.sqrt((Xc ** 2).sum(0) * (gc ** 2).sum() + 1e-30)
        return D, R

    def cos(a, b):
        return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

    base = {s: np.flatnonzero(sess == s) for s in (1, 2, 3)}
    D0, R0 = dirs(base)
    pairs = [(1, 2), (1, 3), (2, 3)]
    boots = {(k, p): [] for k in ("water_diff", "gsw_corr") for p in pairs}
    for _ in range(n_boot):
        bi = {s: rng.choice(ix, size=len(ix), replace=True) for s, ix in base.items()}
        if any(len(np.unique(y[ix])) < 2 for ix in bi.values()):
            continue
        D, R = dirs(bi)
        for p in pairs:
            boots[("water_diff", p)].append(cos(D[p[0]], D[p[1]]))
            boots[("gsw_corr", p)].append(cos(R[p[0]], R[p[1]]))
    rows = []
    for kind, ref in (("water_diff", D0), ("gsw_corr", R0)):
        for a, b in pairs:
            v = boots[(kind, (a, b))]
            rows.append({"quantity": kind, "session_a": f"DAI{DAI[a]}", "session_b": f"DAI{DAI[b]}",
                         "cosine": cos(ref[a], ref[b]), "ci_lo": float(np.percentile(v, 2.5)),
                         "ci_hi": float(np.percentile(v, 97.5)), "status": "post-hoc exploratory"})
    out = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    out.to_csv(OUT / "posthoc_direction_stability.csv", index=False)
    return out


# --------------------------------------------------------------------------
# E1 AUDIT (post-hoc sensitivity analyses, added 2026-12-09 after all H1-H5 results
# were known). None of these changes the frozen H1-H5 estimates; they test robustness.
# --------------------------------------------------------------------------
def _fixed_logreg():
    return make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"))


def _wd_score(m, X):
    d = m.decision_function(X)
    return d if list(m.classes_)[1] == "WD" else -d


def audit_paired_physiology_vs_spectra() -> pd.DataFrame:
    """A1: paired bootstrap, physiology-only vs spectral predictions on IDENTICAL rows.

    Spectral predictions are the canonical nested ones (outputs/tables/potato/potato_predictions.csv,
    VNIR, water_binary) for P0w/P1/P2, and the H4 re-run for P2 (same procedure)."""
    from plant_stress.utils.common import TABLES_POTATO

    H2 = pd.read_csv(OUT / "h2_physiology_predictions.csv")
    SP = pd.read_csv(TABLES_POTATO / "potato_predictions.csv")
    SP = SP[(SP.sensor == "vnir") & (SP.task == "water_binary")].copy()
    SP["session"] = SP.session_date.str.replace("DAI", "").astype(int).map({10: 1, 40: 2, 70: 3})
    rows = []
    for prot in ("P0w", "P1", "P2"):
        a = SP[SP.protocol == prot][["sample_id", "plant_id", "session", "y_true", "y_pred"]]
        b = H2[H2.protocol == prot][["sample_id", "plant_id", "session", "y_true", "y_pred"]]
        for scope, sa, sb in [("pooled", a, b)] + [(f"DAI{DAI[s]}", a[a.session == s], b[b.session == s]) for s in (1, 2, 3)]:
            r = paired_boot_diff(sa, sb, unit="plant_id", strata="session" if scope == "pooled" else None,
                                 n_boot=N_BOOT, seed=SEED)
            rows.append({"protocol": prot, "scope": scope, "bacc_spectral": balanced_accuracy_score(sa.y_true, sa.y_pred),
                         "bacc_physiology": balanced_accuracy_score(sb.y_true, sb.y_pred),
                         "delta_phys_minus_spec": r["delta"], "lo": r["lo"], "hi": r["hi"]})
    return pd.DataFrame(rows)


def audit_trait_and_session_dependence(J: pd.DataFrame) -> pd.DataFrame:
    """A2: physiology-only P2 classifier using each single trait and each leave-one-trait-out set;
    A3: P2 excluding DAI40 from both training and test (is DAI40 driving the pooled 0.638?)."""
    y, sess = J.water_binary.to_numpy(), J.session.to_numpy()
    sets = {"all3": list(TRAITS)}
    sets.update({f"only_{t}": [t] for t in TRAITS})
    sets.update({f"drop_{t}": [u for u in TRAITS if u != t] for t in TRAITS})
    sets["all3_raw_gsw_instead_of_log"] = ["gsw", "Photo", "PhiPS2"]
    rows = []
    for name, cols in sets.items():
        F = J[cols].to_numpy(float)
        for keep, lab in (((1, 2, 3), "all_sessions"), ((1, 3), "excluding_DAI40")):
            pred = np.empty(len(y), dtype=object)
            score = np.full(len(y), np.nan)
            for s in keep:
                tr = np.flatnonzero(np.isin(sess, keep) & (sess != s))
                te = np.flatnonzero(sess == s)
                m = _fixed_logreg().fit(F[tr], y[tr])
                pred[te], score[te] = m.predict(F[te]), _wd_score(m, F[te])
            idx = np.flatnonzero(np.isin(sess, keep))
            D = pd.DataFrame({"plant_id": J.plant_id.to_numpy()[idx], "session": sess[idx], "y_true": y[idx],
                              "y_pred": pred[idx].astype(str), "score": score[idx]}).reset_index(drop=True)
            lo, hi = cluster_boot(D, bacc_df, strata="session")
            rows.append({"feature_set": name, "sessions": lab, "protocol": "P2", "n": len(D), "bacc": bacc_df(D),
                         "ci_lo": lo, "ci_hi": hi, "auc_mean_within_session": mean_session_auc(D)})
    return pd.DataFrame(rows)


def audit_clipping(J: pd.DataFrame) -> pd.DataFrame:
    """A4: H1 for gsw with alternative floors and with the two affected rows dropped, plus a
    rank-based (raw gsw, no transform) version; H2 P2 recomputed under each variant."""
    raw = J.gsw.to_numpy()
    variants = {"floor_0.005 (primary)": np.log(np.clip(raw, 0.005, None)),
                "floor_0.001": np.log(np.clip(raw, 0.001, None)),
                "floor_0.0075": np.log(np.clip(raw, 0.0075, None)),
                "raw_gsw_untransformed": raw,
                "drop_2_negative_rows": np.where(raw > 0, np.log(np.clip(raw, 1e-9, None)), np.nan)}
    y, sess = J.water_binary.to_numpy(), J.session.to_numpy()
    rows = []
    for name, v in variants.items():
        ok = ~np.isnan(v)
        d = J[(sess == 3) & ok]
        vv = v[(sess == 3) & ok]
        g = hedges_g(vv[d.water_binary.to_numpy() == "WD"], vv[d.water_binary.to_numpy() == "WW"])
        p = perm_within_cells(vv, d.water_binary.to_numpy(), d.nem_cell.to_numpy(), 9999, SEED + 3)
        F = np.column_stack([v, J.Photo, J.PhiPS2])
        pred = np.empty(len(y), dtype=object)
        for s in (1, 2, 3):
            tr = np.flatnonzero((sess != s) & ok)
            te = np.flatnonzero((sess == s) & ok)
            pred[te] = _fixed_logreg().fit(F[tr], y[tr]).predict(F[te])
        rows.append({"variant": name, "n_rows": int(ok.sum()), "DAI70_hedges_g_gsw": g, "DAI70_p_perm_gsw": p,
                     "H2_P2_bacc": balanced_accuracy_score(y[ok], pred[ok].astype(str))})
    return pd.DataFrame(rows)


def audit_dai40(J: pd.DataFrame, n_boot: int = N_BOOT) -> pd.DataFrame:
    """A5: DAI40 effect sizes with bootstrap CIs (absence of evidence vs evidence of absence),
    group means across sessions, and the water effect separately in nematode-control vs
    nematode-inoculated plants."""
    rng = np.random.default_rng(SEED)
    rows = []
    for trait in TRAITS:
        for s in (1, 2, 3):
            d = J[J.session == s]
            for subset, q in (("all", d), ("nematode_control", d[d.Nematode == "Control"]),
                              ("nematode_inoculated", d[d.Nematode != "Control"])):
                wd, ww = q[q.water_binary == "WD"][trait].to_numpy(), q[q.water_binary == "WW"][trait].to_numpy()
                bs = [hedges_g(rng.choice(wd, len(wd)), rng.choice(ww, len(ww))) for _ in range(n_boot)]
                rows.append({"trait": trait, "dai": DAI[s], "subset": subset, "n_WD": len(wd), "n_WW": len(ww),
                             "mean_WD": wd.mean(), "mean_WW": ww.mean(), "g": hedges_g(wd, ww),
                             "g_lo": float(np.percentile(bs, 2.5)), "g_hi": float(np.percentile(bs, 97.5))})
    return pd.DataFrame(rows)


def audit_transfer_matrix(J: pd.DataFrame, X: np.ndarray) -> pd.DataFrame:
    """A6: train on ONE session, test on each other session (fixed models, no selection):
    spectra (SNV VNIR, L2 logistic C=1 and PLS-DA 5) and physiology (logistic). Locates
    which training session produces the inverted ranking at DAI10."""
    from plant_stress.models.classical import PLSDA

    y, sess = J.water_binary.to_numpy(), J.session.to_numpy()
    F = J[list(TRAITS)].to_numpy(float)
    models = {"spectra_logreg": (X, _fixed_logreg),
              "spectra_plsda5": (X, lambda: make_pipeline(StandardScaler(), PLSDA(5))),
              "physiology_logreg": (F, _fixed_logreg)}
    rows = []
    for name, (M, mk) in models.items():
        for a in (1, 2, 3):
            m = mk().fit(M[sess == a], y[sess == a])
            for b in (1, 2, 3):
                if a == b:
                    continue
                te = sess == b
                d = m.decision_function(M[te])
                classes = list(m.classes_) if hasattr(m, "classes_") else list(m[-1].classes_)
                sc = (d[:, classes.index("WD")] - d[:, classes.index("WW")]) if np.ndim(d) == 2 else (d if classes[1] == "WD" else -d)
                rows.append({"model": name, "train": f"DAI{DAI[a]}", "test": f"DAI{DAI[b]}",
                             "bacc": balanced_accuracy_score(y[te], m.predict(M[te])),
                             "auc": roc_auc_score(y[te] == "WD", sc)})
    return pd.DataFrame(rows)


def run_audit() -> None:
    J, X = joined("vnir")
    out = {"audit_A1_paired_physiology_vs_spectra": audit_paired_physiology_vs_spectra(),
           "audit_A2A3_trait_session_dependence": audit_trait_and_session_dependence(J),
           "audit_A4_clipping_sensitivity": audit_clipping(J),
           "audit_A5_dai40_effects": audit_dai40(J),
           "audit_A6_transfer_matrix": audit_transfer_matrix(J, X)}
    for k, v in out.items():
        v.assign(status="post-hoc sensitivity").to_csv(OUT / f"{k}.csv", index=False)
        print("\n==", k)
        print(v.round(3).to_string(index=False), flush=True)


# --------------------------------------------------------------------------
# Correction 2026-12-10: recompute summaries from SAVED predictions (no refit)
# --------------------------------------------------------------------------
def resummarise() -> None:
    """Recompute H2/H3/H4/H5 summaries and paired contrasts from the saved prediction files with
    the corrected plant-cluster bootstrap (plants kept whole across sessions)."""
    H2 = pd.read_csv(OUT / "h2_physiology_predictions.csv")
    H3 = pd.read_csv(OUT / "h3_regression_predictions.csv")
    C_ind = pd.read_csv(OUT / "h4_p2_classifier_scores.csv")
    C_tra = pd.read_csv(OUT / "h5_p2_transductive_scores.csv")
    summarise_regression(H3).to_csv(OUT / "h3_regression_metrics.csv", index=False)
    G = H3[(H3.trait == "log_gsw") & (H3.protocol == "P2")].copy()
    G["y_true"] = G.water
    G["score"] = -G.y_pred
    rows = summarise_classification(H2, "H2_physiology_only_logreg")
    rows += summarise_classification(C_ind, "H4_spectral_classifier_inductive")
    rows += summarise_classification(C_tra, "H5_spectral_classifier_TRANSDUCTIVE_centering")
    gauc = {"analysis": "H4_predicted_log_gsw_score", "protocol": "P2", "scope": "pooled", "n": len(G),
            "auc_mean_within_session": mean_session_auc(G)}
    gauc["auc_lo"], gauc["auc_hi"] = cluster_boot(G, mean_session_auc, strata="session")
    rows.append(gauc)
    for s in (1, 2, 3):
        g = G[G.session == s]
        rows.append({"analysis": "H4_predicted_log_gsw_score", "protocol": "P2", "scope": f"DAI{DAI[s]}", "n": len(g),
                     "auc_mean_within_session": roc_auc_score(g.y_true == "WD", g.score)})
        for lab, C in (("H4_spectral_classifier_inductive", C_ind), ("H5_spectral_classifier_TRANSDUCTIVE_centering", C_tra)):
            c = C[C.session == s]
            for r in rows:
                if r["analysis"] == lab and r["scope"] == f"DAI{DAI[s]}":
                    r["auc_mean_within_session"] = roc_auc_score(c.y_true == "WD", c.score)
    pd.DataFrame(rows).to_csv(OUT / "h2_h4_h5_classification_metrics.csv", index=False)
    pa = [{"contrast": "AUC(pred log gsw) - AUC(spectral classifier), P2", **paired_auc(C_ind, G)},
          {"contrast": "AUC(transductive) - AUC(inductive classifier), P2", **paired_auc(C_ind, C_tra)}]
    pb = paired_boot_diff(C_ind, C_tra, unit="plant_id", strata="session", n_boot=N_BOOT, seed=SEED)
    pa.append({"contrast": "bacc(transductive) - bacc(inductive classifier), P2", **{k: pb[k] for k in ("delta", "lo", "hi")}})
    pd.DataFrame(pa).to_csv(OUT / "paired_contrasts.csv", index=False)


def interaction_modality_by_protocol(n_boot: int = 5000, seed: int = SEED) -> pd.DataFrame:
    """POST-HOC interaction (requested by the independent review, 2026-12-10):
        (bacc_phys(P2) - bacc_spec(P2)) - (bacc_phys(P1) - bacc_spec(P1))
    from the canonical saved predictions (spectra: potato_predictions.csv, VNIR, water_binary;
    physiology: h2_physiology_predictions.csv), on identical aligned rows (plant x session).
    Plant-cluster bootstrap: each drawn plant contributes all its rows in all four arms.
    Conditional on this experiment, its three sessions and the fixed out-of-fold predictions."""
    from plant_stress.utils.common import TABLES_POTATO

    H2 = pd.read_csv(OUT / "h2_physiology_predictions.csv")
    SP = pd.read_csv(TABLES_POTATO / "potato_predictions.csv")
    SP = SP[(SP.sensor == "vnir") & (SP.task == "water_binary")].copy()
    arms = {}
    for prot in ("P1", "P2"):
        a = SP[SP.protocol == prot].set_index("sample_id").sort_index()
        b = H2[H2.protocol == prot].set_index("sample_id").sort_index()
        assert a.index.equals(b.index) and (a.y_true.astype(str) == b.y_true.astype(str)).all()
        arms[("spec", prot)], arms[("phys", prot)] = a, b
    idx = arms[("spec", "P1")].index
    for k in arms:
        assert arms[k].index.equals(idx), "all four arms must be on identical rows"
    yt = arms[("spec", "P1")].y_true.astype(str).to_numpy()
    plants = arms[("spec", "P1")].plant_id.astype(str).to_numpy()
    P = {k: v.y_pred.astype(str).to_numpy() for k, v in arms.items()}

    def stat(i):
        b = {k: balanced_accuracy_score(yt[i], v[i]) for k, v in P.items()}
        return (b[("phys", "P2")] - b[("spec", "P2")]) - (b[("phys", "P1")] - b[("spec", "P1")]), b

    allrows = np.arange(len(yt))
    obs, b0 = stat(allrows)
    up = np.unique(plants)
    rows_of = {p: np.flatnonzero(plants == p) for p in up}
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        i = np.concatenate([rows_of[p] for p in rng.choice(up, len(up))])
        vals.append(stat(i)[0])
    lo, hi = np.percentile(vals, [2.5, 97.5])
    R = pd.DataFrame([{"contrast": "(phys P2 - spec P2) - (phys P1 - spec P1)", "estimate": obs, "lo": lo, "hi": hi,
                       "n_boot": n_boot, "n_rows": len(yt), "n_plants": len(up),
                       **{f"bacc_{m}_{p}": v for (m, p), v in b0.items()},
                       "status": "post-hoc; conditional on observed sessions and saved out-of-fold predictions"}])
    R.to_csv(OUT / "posthoc_interaction_modality_by_protocol.csv", index=False)
    return R
