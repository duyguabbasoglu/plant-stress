"""Extension A (E5): physiology vs spectra across time in maize (Zenodo 7807989).

Plan: docs/preregistration/maize_physiology_vs_spectra.md (frozen before any modelling).

A pre-specified matched-modality analysis of an EXISTING dataset. The spectra of these pot-dates
were modelled before (E4, M-X); the LI-6400 physiology has not been. It is a second test of the
Potato-NW modality x protocol interaction, not a confirmation on untouched data.

Primary (TF-B104, day after V5 >= 5):
    I = (bacc_phys(T2) - bacc_spec(T2)) - (bacc_phys(T1) - bacc_spec(T1))
    T1 = StratifiedGroupKFold(4) on pots; T2 = leave one ISO-week time block out.
    95 % CI from 5,000 pot-cluster resamples; each drawn pot contributes all its rows in all four
    arms. Conditional on the observed blocks and the fixed out-of-fold predictions.
Model: StandardScaler + L2 logistic regression (C = 0.1, balanced) for every feature set; no
model selection. The dimension control (PCA-k) is fitted inside each training fold.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline

from plant_stress.data.maize_vib import RAW, load_maize
from plant_stress.evaluation.consolidation import _fixed_lr
from plant_stress.utils.common import TABLES

OUT = TABLES / "maize_physiology"
SEED_T1 = 20260914
N_BOOT = 5000
COND_FLOOR = 0.005
BLOCKS = {"early (wk 14-16)": (14, 15, 16), "mid (wk 17-18)": (17, 18), "late (wk 19-21)": (19, 20, 21)}


def _phys_raw() -> pd.DataFrame:
    P = pd.read_csv(RAW / "TF_DR_env_phys_LWIR.txt", sep="\t", low_memory=False)
    for c in ("Photo", "Cond", "PhiPS2"):
        P[c] = pd.to_numeric(P[c], errors="coerce")
    return P


def _hsi_times(experiment: str) -> pd.DataFrame:
    """Imaging clock times per pot-date from the long VNIR table (first and last image)."""
    from plant_stress.data.maize_vib import DR, TF

    L = pd.read_csv(RAW / (TF if experiment == "TF" else DR), sep="\t", usecols=["potNumber", "date", "time"])
    L = L.drop_duplicates()
    L["pot"] = L.potNumber.astype(str) if experiment == "TF" else "DR" + L.potNumber.astype(str)
    t = pd.to_datetime(L.time.astype(str).str.zfill(6), format="%H%M%S", errors="coerce")
    L["hsi_h"] = t.dt.hour + t.dt.minute / 60 + t.dt.second / 3600
    return L.groupby(["pot", "date"]).hsi_h.agg(hsi_h_first="min", hsi_h_last="max").reset_index()


def aligned(experiment: str = "TF") -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Rows with both physiology and the same-pot, same-day spectrum (identical rows for both
    modalities). Returns (meta incl. traits, X_spec_snv, wavelengths)."""
    P = _phys_raw()
    if experiment == "TF":
        m, X, wl = load_maize("TF", min_day=None)
        keep = m.genotype.astype(str).str.contains("B104").to_numpy()
        m, X = m[keep].reset_index(drop=True), X[keep]
        g = P[P.experiment == "GRAND06"].copy()
        g["pot"] = g.pot.astype(str)
    else:
        m, X, wl = load_maize("DR")
        g = P[P.experiment == "DROUGHT01"].copy()
        g["pot"] = "DR" + g.pot.astype(str)
    g["date"] = g.date_Li
    J = g.merge(m.assign(_row=np.arange(len(m))), on=["pot", "date"], how="inner", suffixes=("_phys", ""))
    assert J.sample_id.is_unique, "one physiology row per pot-date"
    t = pd.to_datetime(J.HHMMSS.astype(str), format="%H:%M:%S", errors="coerce")
    J["li_h"] = t.dt.hour + t.dt.minute / 60 + t.dt.second / 3600
    J = J.merge(_hsi_times(experiment), on=["pot", "date"], how="left")
    J["gap_h"] = J.li_h - J.hsi_h_first
    J["log_cond"] = np.log(np.maximum(J.Cond.to_numpy(float), COND_FLOOR))
    J["y"] = (J.treatment == "drought").astype(int)
    if experiment == "TF":
        wk = pd.to_datetime(J.date.astype(str), format="%y%m%d").dt.isocalendar().week.astype(int)
        J["iso_week"] = wk.to_numpy()
        J["block"] = J.iso_week.map({w: b for b, ws in BLOCKS.items() for w in ws})
    return J, X[J._row.to_numpy()], wl


def nearest_image_spectra(J: pd.DataFrame, wl: np.ndarray) -> np.ndarray:
    """Amendment A-1 sensitivity S-near (TF only): per row, the SNV spectrum of the single image
    of that pot-date nearest the LI-6400 time (pixel-weighted mean reflectance per image)."""
    from plant_stress.data.maize_vib import TF, _snv

    L = pd.read_csv(RAW / TF, sep="\t")
    L["pot"] = L.potNumber.astype(str)
    L = L[L.set_index(["pot", "date"]).index.isin(J.set_index(["pot", "date"]).index)]
    L["w"] = L.pixelNumber * L.mean_refl
    G = L.groupby(["pot", "date", "time", "wvl"]).agg(w=("w", "sum"), n=("pixelNumber", "sum")).reset_index()
    G["refl"] = G.w / G.n
    W = G.pivot_table(index=["pot", "date", "time"], columns="wvl", values="refl").reset_index()
    bands = [c for c in W.columns if not isinstance(c, str)]
    assert np.allclose(np.asarray(bands, float), wl), "same bands as the E4 spectra"
    t = pd.to_datetime(W.time.astype(str).str.zfill(6), format="%H%M%S")
    W["h"] = t.dt.hour + t.dt.minute / 60 + t.dt.second / 3600
    X = np.empty((len(J), len(bands)))
    for r, (p_, d_, h_) in enumerate(zip(J.pot, J.date, J.li_h)):
        c = W[(W.pot == p_) & (W.date == d_)]
        X[r] = c.iloc[int(np.argmin(np.abs(c.h.to_numpy() - h_)))][bands].to_numpy(float)
    return _snv(X)


def alignment_audit() -> pd.DataFrame:
    """Alignment, missingness, timing and design table for both experiments (no modelling)."""
    OUT.mkdir(parents=True, exist_ok=True)
    P = _phys_raw()
    rows = []
    for exp, code in (("TF", "GRAND06"), ("DR", "DROUGHT01")):
        J, _, _ = aligned(exp)
        n_phys = int((P.experiment == code).sum())
        sel = J if exp == "DR" else J[J.day >= 5]
        traits = ["log_cond", "Photo", "PhiPS2"] if exp == "TF" else ["log_cond", "Photo"]
        rows.append({
            "experiment": exp, "phys_rows_in_file": n_phys, "matched_to_spectra": len(J),
            "analysed_rows": len(sel), "pots": sel.pot.nunique(),
            "pots_control": sel[sel.y == 0].pot.nunique(), "pots_drought": sel[sel.y == 1].pot.nunique(),
            "rows_control": int((sel.y == 0).sum()), "rows_drought": int((sel.y == 1).sum()),
            "dates": sel.date.nunique(), "rows_per_pot_min": int(sel.pot.value_counts().min()),
            "rows_per_pot_max": int(sel.pot.value_counts().max()),
            "missing_traits": int(sel[traits].isna().any(axis=1).sum()),
            "cond_le_floor": int((sel.Cond <= COND_FLOOR).sum()),
            "treatment_label_agreement": bool(
                (sel.Treatment.astype(str).str.contains("WW") == (sel.y == 0)).all()
                if exp == "DR" else ((sel.Treatment.astype(str).str.contains("V5") == (sel.y == 1)).all())),
            "gap_h_median": float(sel.gap_h.median()), "gap_h_min": float(sel.gap_h.min()),
            "gap_h_max": float(sel.gap_h.max()), "gap_h_abs_gt_1": int((sel.gap_h.abs() > 1).sum()),
            "licor_leaf_range": f"{int(sel.LicorLeaf.min())}-{int(sel.LicorLeaf.max())}",
        })
    A = pd.DataFrame(rows)
    A.to_csv(OUT / "alignment_audit.csv", index=False)
    J, _, _ = aligned("TF")
    k = J[J.day >= 5]
    pd.crosstab([k.block, k.iso_week], k.treatment).to_csv(OUT / "tf_block_class_counts.csv")
    pd.crosstab(k.pot, k.block).assign(treatment=k.groupby("pot").treatment.first()).to_csv(
        OUT / "tf_pot_by_block.csv")
    D, _, _ = aligned("DR")
    pd.crosstab(D.date, D.level).to_csv(OUT / "dr_date_level_counts.csv")
    return A


def _feature_sets(J: pd.DataFrame, X: np.ndarray, experiment: str):
    traits = ["log_cond", "Photo", "PhiPS2"] if experiment == "TF" else ["log_cond", "Photo"]
    k = len(traits)
    return {
        "physiology": (J[traits].to_numpy(float), None),
        "spectra": (X, None),
        f"spectra PCA-{k}": (X, lambda: PCA(k)),
    }, traits


def _splits(J: pd.DataFrame, experiment: str):
    y, pots = J.y.to_numpy(), J.pot.to_numpy()
    if experiment == "TF":
        g1 = list(StratifiedGroupKFold(4, shuffle=True, random_state=SEED_T1).split(np.zeros(len(y)), y, pots))
        g2 = [(np.flatnonzero(J.block != b), np.flatnonzero(J.block == b)) for b in BLOCKS]
        return {"T1 pot-grouped": g1, "T2 unseen time block": g2}
    g1 = list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED_T1).split(np.zeros(len(y)), y, pots))
    g2 = [(np.flatnonzero(J.date != d), np.flatnonzero(J.date == d)) for d in sorted(J.date.unique())]
    return {"R1 pot-grouped": g1, "R2 unseen date": g2}


def _checks(J, splits, experiment):
    n = len(J)
    for name, F in splits.items():
        te = np.concatenate([t for _, t in F])
        assert len(te) == n and len(np.unique(te)) == n, f"{name}: every row predicted once"
        for tr, t in F:
            if "pot-grouped" in name:
                assert not set(J.pot.iloc[tr]) & set(J.pot.iloc[t]), "pots disjoint"
            else:
                col = "block" if experiment == "TF" else "date"
                assert J[col].iloc[t].nunique() == 1, "one block/date per test fold"
            assert len(np.unique(J.y.iloc[tr])) == 2, "both classes in training"


def predictions(experiment: str = "TF") -> pd.DataFrame:
    J, X, wl = aligned(experiment)
    if experiment == "TF":
        J, X = J[J.day >= 5].reset_index(drop=True), X[(J.day >= 5).to_numpy()]
    feats, _ = _feature_sets(J, X, experiment)
    if experiment == "TF":
        feats["S-near spectra (nearest image)"] = (nearest_image_spectra(J, wl), None)
    splits = _splits(J, experiment)
    _checks(J, splits, experiment)
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for proto, F in splits.items():
            for name, (Z, red) in feats.items():
                prob = np.full(len(J), np.nan)
                for tr, te in F:
                    mdl = make_pipeline(red(), _fixed_lr()) if red else _fixed_lr()
                    mdl.fit(Z[tr], J.y.iloc[tr])
                    prob[te] = mdl.predict_proba(Z[te])[:, 1]
                d = J[["sample_id", "pot", "date", "y"]].copy()
                if experiment == "TF":
                    d["block"] = J.block
                d["protocol"], d["features"], d["prob"] = proto, name, prob
                d["pred"] = (prob >= 0.5).astype(int)
                out.append(d)
    Pdf = pd.concat(out, ignore_index=True)
    # identical row sets across all arms
    sets = Pdf.groupby(["protocol", "features"]).sample_id.apply(lambda s: tuple(sorted(s)))
    assert sets.nunique() == 1, "identical rows across arms"
    OUT.mkdir(parents=True, exist_ok=True)
    Pdf.to_csv(OUT / f"predictions_{experiment}.csv", index=False)
    return Pdf


def _arms(Pdf):
    A = {}
    for (proto, feat), g in Pdf.groupby(["protocol", "features"]):
        A[(proto, feat)] = g.sort_values("sample_id").reset_index(drop=True)
    return A


def _boot_rows(pots: np.ndarray, n_boot: int, seed: int):
    up = np.unique(pots)
    rows_of = {p: np.flatnonzero(pots == p) for p in up}
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        yield np.concatenate([rows_of[p] for p in rng.choice(up, len(up))])


def summarise(experiment: str = "TF", n_boot: int = N_BOOT, seed: int = 0) -> dict[str, pd.DataFrame]:
    Pdf = pd.read_csv(OUT / f"predictions_{experiment}.csv")
    A = _arms(Pdf)
    protos = sorted({p for p, _ in A})
    p_grp, p_hold = [p for p in protos if "pot-grouped" in p][0], [p for p in protos if "pot-grouped" not in p][0]
    base = A[(p_grp, "physiology")]
    y, pots = base.y.to_numpy(), base.pot.astype(str).to_numpy()
    for k, v in A.items():
        assert (v.sample_id.to_numpy() == base.sample_id.to_numpy()).all()
    pred = {k: v.pred.to_numpy() for k, v in A.items()}
    prob = {k: v.prob.to_numpy() for k, v in A.items()}
    feats = sorted({f for _, f in A})
    spec_k = [f for f in feats if f.startswith("spectra PCA")][0]

    def ba(i, k):
        return balanced_accuracy_score(y[i], pred[k][i])

    def auc(i, k):
        return roc_auc_score(y[i], prob[k][i]) if len(np.unique(y[i])) == 2 else np.nan

    def inter(i, spec="spectra"):
        return (ba(i, (p_hold, "physiology")) - ba(i, (p_hold, spec))) - (
            ba(i, (p_grp, "physiology")) - ba(i, (p_grp, spec)))

    allr = np.arange(len(y))
    keys = list(A)
    obs = {"bacc": {k: ba(allr, k) for k in keys}, "auc": {k: auc(allr, k) for k in keys}}
    obs_I, obs_Ik = inter(allr), inter(allr, spec_k)
    near = "S-near spectra (nearest image)"
    obs_In = inter(allr, near) if near in feats else np.nan
    obs_d = {p: ba(allr, (p, "physiology")) - ba(allr, (p, "spectra")) for p in (p_grp, p_hold)}
    bs = {"bacc": {k: [] for k in keys}, "auc": {k: [] for k in keys}, "I": [], "Ik": [], "In": [],
          "d_grp": [], "d_hold": [], "loss_phys": [], "loss_spec": []}
    for i in _boot_rows(pots, n_boot, seed):
        for k in keys:
            bs["bacc"][k].append(ba(i, k))
            bs["auc"][k].append(auc(i, k))
        bs["I"].append(inter(i))
        bs["Ik"].append(inter(i, spec_k))
        bs["In"].append(inter(i, near) if near in feats else np.nan)
        bs["d_grp"].append(ba(i, (p_grp, "physiology")) - ba(i, (p_grp, "spectra")))
        bs["d_hold"].append(ba(i, (p_hold, "physiology")) - ba(i, (p_hold, "spectra")))
        bs["loss_phys"].append(ba(i, (p_grp, "physiology")) - ba(i, (p_hold, "physiology")))
        bs["loss_spec"].append(ba(i, (p_grp, "spectra")) - ba(i, (p_hold, "spectra")))

    def ci(v):
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

    M = []
    for k in keys:
        lo, hi = ci(bs["bacc"][k])
        alo, ahi = ci(bs["auc"][k])
        p = prob[k]
        pc = np.clip(p, 1e-6, 1 - 1e-6)
        M.append({"experiment": experiment, "protocol": k[0], "features": k[1], "n_rows": len(y),
                  "n_pots": len(np.unique(pots)), "bacc": obs["bacc"][k], "bacc_lo": lo, "bacc_hi": hi,
                  "auc": obs["auc"][k], "auc_lo": alo, "auc_hi": ahi,
                  "pred_drought_share": float(pred[k].mean()), "true_drought_share": float(y.mean()),
                  "citl": float(np.log(y.mean() / (1 - y.mean())) - np.mean(np.log(pc / (1 - pc))))})
    M = pd.DataFrame(M)
    I_rows = []
    extra = []
    if "S-near spectra (nearest image)" in feats:
        extra = [("I with S-near spectra (Amendment A-1 sensitivity)", obs_In, bs["In"])]
    for name, o, v in (("I: (phys - spec)[holdout] - (phys - spec)[pot-grouped]", obs_I, bs["I"]),
                       (f"I with {spec_k} (dimension control)", obs_Ik, bs["Ik"]), *extra,
                       ("phys - spec, pot-grouped", obs_d[p_grp], bs["d_grp"]),
                       ("phys - spec, holdout", obs_d[p_hold], bs["d_hold"]),
                       ("boundary loss physiology (grouped - holdout)",
                        obs["bacc"][(p_grp, "physiology")] - obs["bacc"][(p_hold, "physiology")], bs["loss_phys"]),
                       ("boundary loss spectra (grouped - holdout)",
                        obs["bacc"][(p_grp, "spectra")] - obs["bacc"][(p_hold, "spectra")], bs["loss_spec"])):
        lo, hi = ci(v)
        I_rows.append({"experiment": experiment, "estimand": name, "estimate": o, "lo": lo, "hi": hi,
                       "n_boot": n_boot, "n_rows": len(y), "n_pots": len(np.unique(pots)),
                       "primary": name.startswith("I:") and experiment == "TF"})
    I = pd.DataFrame(I_rows)
    est, lo, hi = I.iloc[0][["estimate", "lo", "hi"]]
    I["decision"] = ""
    I.loc[0, "decision"] = ("replicated (I > 0, CI excludes 0)" if lo > 0 else
                            "opposite (I < 0, CI excludes 0)" if hi < 0 else "inconclusive (CI includes 0)")
    # per-domain (held-out block/date) results
    col = "block" if experiment == "TF" else "date"
    dom = base[col].astype(str).to_numpy()
    D = []
    for d in sorted(np.unique(dom)):
        i = np.flatnonzero(dom == d)
        for f in feats:
            k = (p_hold, f)
            D.append({"experiment": experiment, "domain": d, "features": f, "n_rows": len(i),
                      "n_pots": len(np.unique(pots[i])), "n_control": int((y[i] == 0).sum()),
                      "n_drought": int((y[i] == 1).sum()),
                      "bacc": ba(i, k) if len(np.unique(y[i])) == 2 else np.nan,
                      "accuracy": float((pred[k][i] == y[i]).mean()), "auc": auc(i, k),
                      "pred_drought_share": float(pred[k][i].mean())})
    D = pd.DataFrame(D)
    M.to_csv(OUT / f"metrics_{experiment}.csv", index=False)
    I.to_csv(OUT / f"interaction_{experiment}.csv", index=False)
    D.to_csv(OUT / f"per_domain_{experiment}.csv", index=False)
    return {"metrics": M, "interaction": I, "per_domain": D}


def run_all() -> None:
    alignment_audit()
    for e in ("TF", "DR"):
        predictions(e)
        summarise(e)
