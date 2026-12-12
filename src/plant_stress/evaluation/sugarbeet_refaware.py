"""E6 post-review reference-aware sensitivity analyses (NOT part of the prospective plan).

Plan: docs/preregistration/e6_reference_aware_sensitivity.md, frozen internally 2026-12-12
(SHA-256 in the private freeze log) after the exact reference audit and before any model here
was fitted. Fixed L2 logistic regression; nothing tuned. Bed and treatment remain completely
confounded (three beds, one control bed).
"""
from __future__ import annotations

import json
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

from plant_stress.data.sugarbeet import INTERIM, MIN_PLANT_PX, RAW, SEED, WIN, load_black, reflectance
from plant_stress.evaluation import sugarbeet as sb
from plant_stress.evaluation.consolidation import _fixed_lr
from plant_stress.evaluation.stats import boot_ci, paired_boot_diff
from plant_stress.evaluation.sugarbeet_reference import acquisition_table

OUT = sb.OUT
N_BOOT = 2000
U_CACHE = INTERIM / "uncorrected.npz"


# ------------------------------------------------------------------------------------------
# Uncorrected plant values: U1 (corrected-image mask) and U2 (reference-independent Otsu mask)
def otsu_threshold(v: np.ndarray, bins: int = 256) -> float:
    lo, hi = np.percentile(v, [1, 99])
    if hi <= lo:
        return float(hi)
    h, e = np.histogram(np.clip(v, lo, hi), bins=bins, range=(lo, hi))
    c = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    between = w0 * w1 * (m0 - m1) ** 2
    return float(c[int(np.argmax(between[:-1]))])


def uncorrected_features(M: pd.DataFrame) -> dict:
    """Per included cube (pre + stress windows): U1, U2 spectra and mask QA. Cached in data/interim."""
    import imagecodecs

    from plant_stress.data.sugarbeet import NDVI_PLANT

    if U_CACHE.exists():
        Z = np.load(U_CACHE, allow_pickle=False)
        return {k: Z[k] for k in Z.files}
    black = load_black()
    D = M[M.included & M.window.isin(["pre", "stress"])]
    out = {k: [] for k in ("sample_id", "U1", "U2", "n_u2_px", "jaccard", "n_corr_px")}
    for r in D.itertuples():
        f = RAW / "hsi" / r.plant_id / r.date / r.hour / "hsi_000.jp2"
        meta = json.loads(f.with_suffix(".json").read_text())
        raw = imagecodecs.jpeg2k_decode(f.read_bytes())
        raw = raw if raw.shape[0] == 300 else np.moveaxis(raw, -1, 0)
        wl = np.asarray(meta["wavelengths"], float)
        red_b, nir_b, band = (wl >= 660) & (wl <= 680), (wl >= 790) & (wl <= 810), (wl >= 400) & (wl <= 1000)
        C = reflectance(raw[:, WIN, WIN], meta, black)
        rc, nc = C[red_b].mean(0), C[nir_b].mean(0)
        m1 = (nc - rc) / np.maximum(nc + rc, 1e-6) > NDVI_PLANT
        U = raw[:, WIN, WIN].astype(np.float32) / 255.0 - black[:, None, None]
        ru, nu = U[red_b].mean(0), U[nir_b].mean(0)
        idx = (nu - ru) / np.maximum(nu + ru, 1e-6)
        m2 = idx > otsu_threshold(idx.ravel())
        out["sample_id"].append(r.sample_id)
        out["U1"].append(np.median(U[band][:, m1], axis=1))
        out["U2"].append(np.median(U[band][:, m2], axis=1) if m2.sum() else np.full(band.sum(), np.nan))
        out["n_u2_px"].append(int(m2.sum()))
        out["n_corr_px"].append(int(m1.sum()))
        out["jaccard"].append(float((m1 & m2).sum() / max((m1 | m2).sum(), 1)))
    Z = {k: np.asarray(v) for k, v in out.items()}
    np.savez_compressed(U_CACHE, **Z)
    return Z


# ------------------------------------------------------------------------------------------
def components(D: pd.DataFrame) -> np.ndarray:
    """Connected components of cubes linked by same plant_id or same reference_id."""
    parent = list(range(len(D)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for col in ("plant_id", "reference_id"):
        for _, idx in D.groupby(col).indices.items():
            for j in idx[1:]:
                a, b = find(idx[0]), find(j)
                if a != b:
                    parent[b] = a
    roots = np.array([find(i) for i in range(len(D))])
    return pd.factorize(roots)[0]


def _sgkf(D, groups):
    return list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(D)), D.y, groups))


def _by_day(D, base):
    out = []
    for tr_g, te_g in base:
        te_set, tr_set = np.zeros(len(D), bool), np.zeros(len(D), bool)
        te_set[te_g], tr_set[tr_g] = True, True
        for d in sorted(D.date.unique()):
            day = (D.date == d).to_numpy()
            te = np.flatnonzero(te_set & day)
            if len(te):
                out.append((np.flatnonzero(tr_set & ~day), te))
    return out


def boundaries(D: pd.DataFrame) -> dict:
    P = _sgkf(D, D.plant_id)
    RG = _sgkf(D, D.bed_row)
    return {"P plant-grouped (original)": P, "RG bed-row grouped": RG,
            "CC dependency components": _sgkf(D, components(D)),
            "PD unseen plant + unseen day": _by_day(D, P), "RD unseen row + unseen day": _by_day(D, RG)}


def check_splits(D, splits, name) -> dict:
    y, pid, rid = D.y.to_numpy(), D.plant_id.to_numpy(), D.reference_id.to_numpy()
    seen = np.zeros(len(D), int)
    ok_class = True
    for tr, te in splits:
        seen[te] += 1
        if len(np.unique(y[tr])) < 2:
            ok_class = False
        if not name.startswith("P plant-grouped"):
            assert not set(rid[tr]) & set(rid[te]), f"{name}: shared reference across train/test"
            if "row" in name or "components" in name or "plant" in name:
                assert not set(pid[tr]) & set(pid[te]), f"{name}: plant in train and test"
    assert seen.max() <= 1, f"{name}: an observation was predicted more than once"
    return {"all_training_folds_two_classes": ok_class, "coverage": float((seen == 1).mean()),
            "n_folds": len(splits)}


def _fit(X, y, splits):
    prob, split_id = np.full(len(y), np.nan), np.full(len(y), -1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k, (tr, te) in enumerate(splits):
            if len(np.unique(y[tr])) < 2 or len(te) == 0:
                continue
            prob[te] = _fixed_lr().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            split_id[te] = k
    return prob, split_id


def _summ(f: pd.DataFrame) -> dict:
    cp = boot_ci(f, "plant_id", "bed", n_boot=N_BOOT, seed=0)
    cr = boot_ci(f, "bed_row", "bed", n_boot=N_BOOT, seed=0)
    return {"bacc": cp["point"], "plant_lo": cp["lo"], "plant_hi": cp["hi"], "row_lo": cr["lo"], "row_hi": cr["hi"],
            "auc": roc_auc_score(f.y, f.prob) if f.y.nunique() == 2 else np.nan,
            "n_rows": len(f), "n_plants": f.plant_id.nunique(), "n_bed_rows": f.bed_row.nunique(),
            "n_references": f.reference_id.nunique(),
            "n_control_rows": int((f.y == 0).sum()), "n_deficit_rows": int((f.y == 1).sum()),
            "pred_deficit_share": float(f.y_pred.mean())}


def run() -> dict[str, pd.DataFrame]:
    M, F = sb.load()
    A = acquisition_table(M)
    M = M.merge(A[["sample_id", "reference_id", "acquisition_id", "row", "bed_row"]], on="sample_id")
    U = uncorrected_features(M)
    uidx = pd.Series(np.arange(len(U["sample_id"])), index=U["sample_id"])
    keep = M.included.to_numpy()
    preds, res, folds = [], [], []
    feats_by_window = {}
    for w in ("pre", "stress"):
        idx = np.flatnonzero(keep & (M.window == w).to_numpy())
        D = M.iloc[idx].reset_index(drop=True)
        ui = uidx.loc[D.sample_id].to_numpy()
        u2_ok = U["n_u2_px"][ui] >= MIN_PLANT_PX
        sets = {"S plant spectra": (F["plant"][idx], np.ones(len(D), bool)),
                "R gray reference only": (F["ref"][idx], np.ones(len(D), bool)),
                "G background only": (F["bg"][idx], (D.n_bg_px >= MIN_PLANT_PX).to_numpy()),
                "Z canopy size only": (D[["n_plant_px"]].to_numpy(float), np.ones(len(D), bool)),
                "U1 uncorrected values, corrected-image mask": (sb._snv(U["U1"][ui]), np.ones(len(D), bool)),
                "U2 uncorrected values, reference-independent mask": (sb._snv(np.nan_to_num(U["U2"][ui])), u2_ok)}
        if w == "stress":
            P = feats_by_window["pre"]
            pre_mean = pd.DataFrame(P[1]).groupby(P[0].plant_id.to_numpy()).mean()
            has = D.plant_id.isin(pre_mean.index).to_numpy()
            Xb = np.full_like(F["plant"][idx], np.nan)
            Xb[has] = F["plant"][idx][has] - pre_mean.loc[D.plant_id[has]].to_numpy()
            sets["B plant-referenced (minus own pre mean)"] = (Xb, has)
        feats_by_window[w] = (D, F["plant"][idx])
        for fname, (X, ok) in sets.items():
            Dk, Xk = D[ok].reset_index(drop=True), X[ok]
            for bname, sp in boundaries(Dk).items():
                chk = check_splits(Dk, sp, bname)
                prob, sid = _fit(Xk, Dk.y.to_numpy(), sp)
                name = f"{w} | {fname} | {bname}"
                done = np.isfinite(prob)
                f = Dk.loc[done, ["sample_id", "plant_id", "bed", "bed_row", "reference_id", "date", "y"]].copy()
                f["prob"], f["split_id"], f["analysis"] = prob[done], sid[done], name
                f["window"], f["features"], f["boundary"] = w, fname, bname
                f["y_true"], f["y_pred"] = f.y, (f.prob >= 0.5).astype(int)
                assert len(f) == int(round(chk["coverage"] * len(Dk))) or not chk["all_training_folds_two_classes"]
                preds.append(f)
                status = "evaluated" if chk["all_training_folds_two_classes"] and chk["coverage"] == 1 else "not testable"
                row = {"window": w, "features": fname, "boundary": bname, "status": status,
                       "eligible_rows": len(Dk), **chk, "n_groups_plants": Dk.plant_id.nunique(),
                       "n_groups_bed_rows": Dk.bed_row.nunique(), "n_groups_components": int(components(Dk).max() + 1)}
                if status == "evaluated":
                    row.update(_summ(f))
                res.append(row)
                for k, (tr, te) in enumerate(sp):
                    folds.append(pd.DataFrame({"analysis": name, "split_id": k, "sample_id": Dk.sample_id.iloc[te].to_numpy()}))
    Pdf = pd.concat(preds, ignore_index=True)
    R = pd.DataFrame(res)
    # paired contrasts P - RG (identical rows), row-cluster paired bootstrap
    con = []
    for (w, fname), g in Pdf.groupby(["window", "features"], sort=False):
        a = g[g.boundary == "RG bed-row grouped"]
        b = g[g.boundary == "P plant-grouped (original)"]
        if len(a) and len(a) == len(b):
            d = paired_boot_diff(a, b, "bed_row", "bed", n_boot=N_BOOT, seed=0)
            con.append({"window": w, "features": fname, "contrast": "P plant-grouped - RG bed-row grouped",
                        "delta": d["delta"], "row_lo": d["lo"], "row_hi": d["hi"], "n_rows": len(a)})
    Cn = pd.DataFrame(con)
    qa = pd.DataFrame({"sample_id": U["sample_id"], "n_u2_px": U["n_u2_px"], "n_corrected_px": U["n_corr_px"],
                       "jaccard_u2_vs_corrected": U["jaccard"]}).merge(M[["sample_id", "bed", "window"]], on="sample_id")
    Q = qa.groupby(["window", "bed"]).agg(cubes=("sample_id", "size"),
                                          u2_excluded_lt200=("n_u2_px", lambda v: int((v < MIN_PLANT_PX).sum())),
                                          median_u2_px=("n_u2_px", "median"), median_corrected_px=("n_corrected_px", "median"),
                                          median_jaccard=("jaccard_u2_vs_corrected", "median"),
                                          min_jaccard=("jaccard_u2_vs_corrected", "min")).reset_index()
    Pdf.to_csv(OUT / "refaware_predictions.csv", index=False)
    pd.concat(folds, ignore_index=True).to_csv(OUT / "refaware_folds.csv", index=False)
    R.to_csv(OUT / "refaware_results.csv", index=False)
    Cn.to_csv(OUT / "refaware_contrasts.csv", index=False)
    Q.to_csv(OUT / "refaware_u2_mask_qa.csv", index=False)
    return {"results": R, "contrasts": Cn, "qa": Q}
