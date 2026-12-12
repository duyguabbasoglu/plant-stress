"""Extension E4: independent-laboratory test in maize (VIB-UGent PHENOVISION).

Plan (frozen before any spectrum was modelled): docs/preregistration/maize_vib_independent_lab.md.
Protocols M-R, M-P, M-W, M-WP, M-G (primary set, day >= 5 and day >= 10 sensitivity), M-0 (day 0),
M-X (TF -> DR). Outputs: outputs/tables/maize_vib/
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from plant_stress.data.maize_vib import load_maize
from plant_stress.evaluation.potato2021 import fit_select_predict
from plant_stress.evaluation.protocols import candidate_configs
from plant_stress.evaluation.stats import boot_ci, metrics, paired_boot_diff, paired_cluster_permutation
from plant_stress.utils.common import SEED, TABLES

OUT = TABLES / "maize_vib"
N_PERM = 5000  # paired prediction-swap test for contrasts (not a treatment-randomisation test)
CLASSES = ["control", "drought"]


def enumerate_splits(meta: pd.DataFrame, seed: int = SEED):
    """Yield (protocol, split_id, train_idx, test_idx, inner_kind, inner_group) for the primary set.

    inner_group says which array plays the 'session' role in the inner splits."""
    n = len(meta)
    pots, wk, gen = meta.pot.to_numpy(), meta.week_block.to_numpy(), meta.genotype.to_numpy()
    strat = meta.genotype + "_" + meta.treatment
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), strat)):
        yield "M-R", f"fold{f}", tr, te, "random", "week"
    for f, (tr, te) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(np.zeros(n), strat, pots)):
        yield "M-P", f"fold{f}", tr, te, "plant", "week"
    for w in np.unique(wk):
        te = np.flatnonzero(wk == w)
        yield "M-W", f"week{w}", np.flatnonzero(wk != w), te, "session", "week"
        tr = np.flatnonzero((wk != w) & ~np.isin(pots, pots[te]))
        yield "M-WP", f"week{w}", tr, te, "plant_session", "week"
    for g in np.unique(gen):
        yield "M-G", f"geno_{g}", np.flatnonzero(gen != g), np.flatnonzero(gen == g), "session", "genotype"


def check_split(meta, protocol, tr, te):
    P, W, G = meta.pot.to_numpy(), meta.week_block.to_numpy(), meta.genotype.to_numpy()
    assert not set(meta.sample_id[tr]) & set(meta.sample_id[te]), "row leakage"
    if protocol in ("M-P", "M-WP", "M-0"):
        assert not set(P[tr]) & set(P[te]), "POT LEAKAGE"
    if protocol in ("M-W", "M-WP"):
        assert not set(W[tr]) & set(W[te]), "WEEK LEAKAGE"
    if protocol == "M-G":
        assert not set(G[tr]) & set(G[te]), "GENOTYPE LEAKAGE"


def _rows(analysis, protocol, sid, meta, te, y, pred, score):
    return [{"analysis": analysis, "protocol": protocol, "split_id": sid, "sample_id": meta.sample_id[j],
             "pot": meta.pot[j], "genotype": meta.genotype[j], "week_block": int(meta.week_block[j]), "y_true": y[j], "y_pred": pred[i], "score": float(score[i])}
            for i, j in enumerate(te)]


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    configs = candidate_configs()
    preds, sel = [], []

    def go(analysis, meta, X, splits):
        y, pots = meta.treatment.to_numpy(), meta.pot.to_numpy()
        for protocol, sid, tr, te, inner, ig in splits:
            check_split(meta, protocol, tr, te)
            grp = meta.genotype.to_numpy() if ig == "genotype" else meta.week_block.to_numpy()
            pred, score, cfg, isc = fit_select_predict(X, y, pots, grp, tr, te, inner, SEED, configs)
            sel.append({"analysis": analysis, "protocol": protocol, "split_id": sid, "selected": cfg, "inner_kind": inner,
                        "inner_bacc": isc, "n_train": len(tr), "n_test": len(te)})
            preds.extend(_rows(analysis, protocol, sid, meta, te, y, pred, score))
            print(f"{analysis:8} {protocol:5} {sid:16} {cfg:28} bacc={balanced_accuracy_score(y[te], pred):.3f}", flush=True)
        pd.DataFrame(preds).to_csv(OUT / "predictions.csv", index=False)
        pd.DataFrame(sel).to_csv(OUT / "selection.csv", index=False)

    for analysis, md in (("day5", 5), ("day10", 10)):
        meta, X, _ = load_maize("TF", min_day=md)
        go(analysis, meta, X, enumerate_splits(meta))
    # M-0 negative control: day-0 rows, pot-grouped 5-fold
    m0, X0, _ = load_maize("TF", day=0)
    strat = m0.genotype + "_" + m0.treatment
    sp = [("M-0", f"fold{f}", tr, te, "plant", "week") for f, (tr, te) in
          enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(m0)), strat, m0.pot))]
    go("day0", m0, X0, sp)
    # M-X: TF (day >= 5) -> DR
    mt, Xt, wt = load_maize("TF", min_day=5)
    md_, Xd, wd = load_maize("DR")
    assert np.array_equal(wt, wd)
    meta = pd.concat([mt, md_.drop(columns="level")], ignore_index=True)
    meta["week_block"] = meta.week_block.fillna(0).astype(int)
    X = np.vstack([Xt, Xd])
    tr, te = np.arange(len(mt)), np.arange(len(mt), len(meta))
    go("tf2dr", meta, X, [("M-X", "TF->DR", tr, te, "plant", "week")])
    summarise()


def summarise() -> None:
    P = pd.read_csv(OUT / "predictions.csv")
    rows, conf = [], []
    for (an, prot), R in P.groupby(["analysis", "protocol"]):
        scopes = [("pooled", R)] + [(f"geno_{g}", Q) for g, Q in R.groupby("genotype")]
        if an != "tf2dr":
            scopes += [(f"week{w}", Q) for w, Q in R.groupby("week_block")]
        for scope, Q in scopes:
            m = metrics(Q.y_true, Q.y_pred, CLASSES)
            ci = boot_ci(Q, "pot", "genotype", seed=SEED) if scope == "pooled" else {"lo": np.nan, "hi": np.nan}
            auc = np.nan
            if Q.y_true.nunique() == 2:
                from sklearn.metrics import roc_auc_score
                auc = roc_auc_score(Q.y_true == "drought", Q.score)
            rows.append({"analysis": an, "protocol": prot, "scope": scope, **m, "ci_lo": ci["lo"], "ci_hi": ci["hi"],
                         "auc": auc, "share_pred_drought": float((Q.y_pred == "drought").mean())})
            if scope == "pooled":
                cm = confusion_matrix(Q.y_true, Q.y_pred, labels=CLASSES)
                conf.append({"analysis": an, "protocol": prot, "CC": cm[0, 0], "CD": cm[0, 1], "DC": cm[1, 0], "DD": cm[1, 1]})
    M = pd.DataFrame(rows)
    M.to_csv(OUT / "metrics.csv", index=False)
    pd.DataFrame(conf).to_csv(OUT / "confusion.csv", index=False)
    pc = []
    for an in ("day5", "day10"):
        A = P[P.analysis == an]
        g = {p: A[A.protocol == p] for p in A.protocol.unique()}
        for a, b, label in (("M-WP", "M-P", "M1 primary: P - WP"), ("M-W", "M-P", "M1 secondary: P - W"),
                            ("M-G", "M-P", "M2: P - G"), ("M-P", "M-R", "M5: R - P"), ("M-WP", "M-W", "W - WP")):
            d = paired_boot_diff(g[a], g[b], "pot", "genotype", seed=SEED)
            d["boot_tail_le_0"] = d.pop("p_le_0")  # a bootstrap tail proportion, NOT a p-value
            t = paired_cluster_permutation(g[a], g[b], "pot", n_perm=N_PERM, seed=SEED)
            pc.append({"analysis": an, "contrast": label, **d, "p_two_sided": t["p_perm_two_sided"], "n_perm": t["n_perm"]})
    C = pd.DataFrame(pc)
    # Correction 2026-12-10: p-values come from a paired pot-level prediction-swap test (never 0);
    # previously 2*min(tail) of the bootstrap distribution, which gave p = 0. CIs remain primary.
    # Holm across the two pre-specified tests (M1 primary, M2) on the primary set (day5)
    k = C.index[(C.analysis == "day5") & C.contrast.isin(["M1 primary: P - WP", "M2: P - G"])]
    ps = C.loc[k, "p_two_sided"].sort_values()
    C["p_holm"] = np.nan
    for r, (i, p) in enumerate(ps.items()):
        C.loc[i, "p_holm"] = min(1.0, max(p * (len(ps) - r), *(C.loc[ps.index[:r], "p_holm"].tolist() or [0])))
    C.to_csv(OUT / "paired.csv", index=False)
    print(M[M.scope == "pooled"][["analysis", "protocol", "n", "bacc", "ci_lo", "ci_hi", "auc", "share_pred_drought"]]
          .round(3).to_string(index=False))
    print(C.round(3).to_string(index=False))


def posthoc_day0_permutation(n_perm: int = 100) -> pd.DataFrame:
    """POST-HOC (not in the frozen plan; run after M-0 came out below chance).

    Null distribution of the M-0 pipeline (same nested selection, same pot-grouped folds) under
    treatment labels permuted between pots within genotype. Below-chance cross-validated accuracy
    on label-free data is a known property of grouped CV with small samples; this checks whether
    0.360 is inside that null distribution."""
    m0, X0, _ = load_maize("TF", day=0)
    configs = candidate_configs()
    pots = m0.pot.to_numpy()
    pot_lab = m0.drop_duplicates("pot").set_index("pot")[["genotype", "treatment"]]
    rng = np.random.default_rng(SEED)
    out = []
    for b in range(n_perm + 1):
        lab = pot_lab.copy()
        if b > 0:  # b = 0 is the observed labelling
            lab["treatment"] = lab.groupby("genotype").treatment.transform(lambda s: rng.permutation(s.to_numpy()))
        y = m0.pot.map(lab.treatment).to_numpy()
        strat = m0.genotype.to_numpy() + "_" + y
        pred = np.empty(len(y), dtype=object)
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(y)), strat, pots):
            pred[te] = fit_select_predict(X0, y, pots, m0.week_block.to_numpy(), tr, te, "plant", SEED, configs)[0]
        out.append({"perm": b, "bacc": balanced_accuracy_score(y, pred.astype(str))})
        if b % 10 == 0:
            print(b, round(out[-1]["bacc"], 3), flush=True)
    R = pd.DataFrame(out)
    R.to_csv(OUT / "posthoc_day0_permutation.csv", index=False)
    obs, null = R.bacc[0], R.bacc[1:]
    print(f"observed {obs:.3f}; null mean {null.mean():.3f}, 2.5-97.5% {null.quantile(.025):.3f}-{null.quantile(.975):.3f}; "
          f"P(null <= obs) = {(null <= obs).mean():.3f}")
    return R
