"""Extension B (E6): prospective test of the validity checklist on ADA 2025 sugar beet.

Plan: docs/preregistration/prospective_checklist_test.md (frozen 2026-12-09T21:57Z; Amendment B-1
frozen 2026-12-09T22:25Z, before any drawn archive was downloaded). Every analysis below is the
one written there; statuses follow its pre-specified rules.

Known before modelling (from the documentation, not from this analysis): treatment = bed, one
control bed (W1), two deficit beds (W2, W3). No analysis here separates a bed effect from a
deficit effect at bed level.
"""
from __future__ import annotations

import json
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from plant_stress.data.sugarbeet import INTERIM, MIN_PLANT_PX, RAW, SEED, selected_plants
from plant_stress.evaluation.calibration import cal_slope_intercept, classify_domain, oracle_bacc
from plant_stress.evaluation.consolidation import _fixed_lr
from plant_stress.evaluation.stats import boot_ci, paired_boot_diff, paired_cluster_permutation
from plant_stress.utils.common import TABLES

OUT = TABLES / "sugarbeet"
N_BOOT, N_PERM = 2000, 5000
PRE = ("2025_08_25", "2025_09_02")
STRESS = ("2025_09_04", "2025_09_14")
FWD_FIRST_TEST = "2025_09_07"


def _snv(A):
    return (A - A.mean(1, keepdims=True)) / np.maximum(A.std(1, keepdims=True), 1e-12)


def load() -> tuple[pd.DataFrame, dict]:
    M = pd.read_csv(INTERIM / "cube_meta.csv", dtype={"date": str, "hour": str})
    Z = np.load(INTERIM / "spectra.npz")
    M["y"] = M.bed.isin(["W2", "W3"]).astype(int)
    M["window"] = np.where((M.date >= PRE[0]) & (M.date <= PRE[1]), "pre",
                           np.where((M.date >= STRESS[0]) & (M.date <= STRESS[1]), "stress",
                                    np.where(M.date == "2025_09_03", "cutoff day", "other")))
    M["included"] = M.n_plant_px >= MIN_PLANT_PX
    M["sample_id"] = M.plant_id + "|" + M.date
    M["row_idx"] = M.position.str[0].map(lambda c: ord(c) - ord("A"))
    M["col_idx"] = M.position.str[1:].astype(int)
    feats = {"plant": _snv(Z["plant"]), "bg": _snv(np.nan_to_num(Z["bg"])), "ref": Z["ref"],
             "wl": Z["wl"]}
    return M, feats


# ------------------------------------------------------------------------------------------
def design_audit() -> pd.DataFrame:
    """IDs, repeated observations, run selection, missingness, exclusions, reference sharing."""
    OUT.mkdir(parents=True, exist_ok=True)
    M, F = load()
    plants = selected_plants()
    rows = []
    for p in plants:
        s = json.loads((RAW / "listings" / f"{p}.json").read_text())
        dates = sorted({r.split("/")[0] for r in s["runs"]})
        rows.append({"plant_id": p, "bed": p[:2], "runs_in_archive": s["n_runs_in_archive"],
                     "first_date": dates[0], "last_date": dates[-1],
                     "days_picked_25Aug_14Sep": len(s["picked"]),
                     "hours_used": ",".join(sorted(set(s["picked"].values()))),
                     "non15h_days": sum(h != "15" for h in s["picked"].values())})
    A = pd.DataFrame(rows)
    A.to_csv(OUT / "audit_plants.csv", index=False)
    # missing / excluded plant-days per bed and day
    days = sorted(M.date.unique())
    grid = pd.MultiIndex.from_product([plants, days], names=["plant_id", "date"]).to_frame(index=False)
    G = grid.merge(M[["plant_id", "date", "n_plant_px", "included"]], how="left")
    G["bed"] = G.plant_id.str[:2]
    G["status"] = np.where(G.n_plant_px.isna(), "missing run",
                           np.where(G.included, "included", f"excluded (<{MIN_PLANT_PX} plant px)"))
    pd.crosstab([G.date], [G.bed, G.status]).to_csv(OUT / "audit_bed_day_status.csv")
    # gray reference sharing: identical W within (date, hour, bed, row letter)?
    M["ref_key"] = [hash(np.round(r, 6).tobytes()) for r in F["ref"]]
    M["row_letter"] = M.position.str[0]
    share = M.groupby(["date", "hour", "bed", "row_letter"]).ref_key.nunique()
    cross = M.groupby(["date", "hour", "ref_key"]).bed.nunique()
    R = pd.DataFrame([{
        "plants": len(plants), "plant_days_expected": len(grid), "plant_days_with_cube": int(G.n_plant_px.notna().sum()),
        "plant_days_included": int(G.included.fillna(False).sum()),
        "ref_groups_bed_row_run": int(len(share)), "ref_groups_with_one_spectrum": int((share == 1).sum()),
        "ref_spectra_shared_across_beds": int((cross > 1).sum()),
        "pre_rows_included": int((M.included & (M.window == "pre")).sum()),
        "stress_rows_included": int((M.included & (M.window == "stress")).sum()),
        "treatment_bed_confounding": "complete (W1 control; W2, W3 deficit)",
    }])
    R.to_csv(OUT / "audit_summary.csv", index=False)
    return R


# ------------------------------------------------------------------------------------------
def _fit_predict(X, y, splits):
    """Fit the fixed model per fold. A fold whose training set lacks a class is an error (no silent
    loss of coverage); every test row must receive exactly one prediction."""
    prob = np.full(len(y), np.nan)
    hits = np.zeros(len(y), int)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for tr, te in splits:
            if len(te) == 0:
                continue
            if len(np.unique(y[tr])) < 2:
                raise ValueError("training fold lacks a class; protocol not testable as specified")
            prob[te] = _fixed_lr().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            hits[te] += 1
    assert hits.max() <= 1, "an observation was predicted more than once"
    tested = np.unique(np.concatenate([te for _, te in splits])) if splits else np.array([], int)
    assert np.isfinite(prob[tested]).all(), "a test observation received no prediction"
    return prob


def _split_ids(n, splits):
    sid = np.full(n, -1)
    for k, (_, te) in enumerate(splits):
        sid[te] = k
    return sid


def _plant_folds(D):
    return list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(
        np.zeros(len(D)), D.y, D.plant_id))


def _lodo(D):
    return [(np.flatnonzero(D.date != d), np.flatnonzero(D.date == d)) for d in sorted(D.date.unique())]


def _bed_heldout(D):
    w1 = [p for p in selected_plants() if p.startswith("W1_")]
    a, b = set(w1[:4]), set(w1[4:])
    pid, bed = D.plant_id.to_numpy(), D.bed.to_numpy()
    in_a, in_b = np.isin(pid, list(a)), np.isin(pid, list(b))
    f1 = (np.flatnonzero(in_a | (bed == "W2")), np.flatnonzero(in_b | (bed == "W3")))
    f2 = (np.flatnonzero(in_b | (bed == "W3")), np.flatnonzero(in_a | (bed == "W2")))
    return [f1, f2]


def _joint(D):
    out = []
    for tr_p, te_p in _plant_folds(D):
        pt = set(D.plant_id.iloc[te_p])
        for d in sorted(D.date.unique()):
            te = np.flatnonzero((D.date == d).to_numpy() & D.plant_id.isin(pt).to_numpy())
            tr = np.flatnonzero((D.date != d).to_numpy() & ~D.plant_id.isin(pt).to_numpy())
            out.append((tr, te))
    return out


def _forward(D):
    days = sorted(D.date.unique())
    return [(np.flatnonzero(D.date < d), np.flatnonzero(D.date == d)) for d in days if d >= FWD_FIRST_TEST]


def _frame(D, prob, name, splits=None):
    ok = np.isfinite(prob)
    f = D.loc[ok, ["sample_id", "plant_id", "bed", "date", "y"]].copy()
    f["prob"], f["analysis"] = prob[ok], name
    if splits is not None:
        f["split_id"] = _split_ids(len(D), splits)[ok]
    f["y_true"], f["y_pred"] = f.y, (f.prob >= 0.5).astype(int)
    return f


def _ci(f):
    c = boot_ci(f, "plant_id", "bed", n_boot=N_BOOT, seed=0)
    auc = roc_auc_score(f.y, f.prob) if f.y.nunique() == 2 else np.nan
    return {"bacc": c["point"], "lo": c["lo"], "hi": c["hi"], "auc": auc,
            "n_rows": len(f), "n_plants": f.plant_id.nunique(),
            "n_control_rows": int((f.y == 0).sum()), "n_deficit_rows": int((f.y == 1).sum()),
            "pred_deficit_share": float(f.y_pred.mean())}


def run_checks() -> dict[str, pd.DataFrame]:
    OUT.mkdir(parents=True, exist_ok=True)
    M, F = load()
    keep = M.included.to_numpy()
    preds = []

    def win(w):
        i = np.flatnonzero(keep & (M.window == w).to_numpy())
        return M.iloc[i].reset_index(drop=True), i

    S, si = win("stress")
    P, pi = win("pre")
    Xs, Xp = F["plant"][si], F["plant"][pi]
    ys = S.y.to_numpy()
    # A2 ladder (stress window)
    ladder = {
        "N0 random rows": list(StratifiedKFold(5, shuffle=True, random_state=SEED).split(Xs, ys)),
        "A plant-grouped": _plant_folds(S),
        "B leave-one-day-out": _lodo(S),
        "C deficit-bed held out": _bed_heldout(S),
        "A2-D unseen plant + unseen day": _joint(S),
        "A2-F forward chronological": _forward(S),
    }
    for name, sp in ladder.items():
        preds.append(_frame(S, _fit_predict(Xs, ys, sp), f"stress | {name}", sp))
    # B1 pre-treatment control (primary) and nuisance baselines, both windows
    for wname, D, idx in (("pre", P, pi), ("stress", S, si)):
        y = D.y.to_numpy()
        folds = _plant_folds(D)
        sets = {"spectra (plant pixels)": F["plant"][idx],
                "B2-pos within-bed position": D[["row_idx", "col_idx"]].to_numpy(float),
                "B6-ref gray reference only": F["ref"][idx],
                "B6-bg background only": F["bg"][idx],
                "B6-size canopy size only": D[["n_plant_px"]].to_numpy(float)}
        for name, X in sets.items():
            if name.startswith("B6-bg"):
                ok = (D.n_bg_px >= MIN_PLANT_PX).to_numpy()      # Amendment B-2
                Db = D[ok].reset_index(drop=True)
                if Db.groupby("y").plant_id.nunique().reindex([0, 1]).fillna(0).min() < 5:
                    continue                                       # "not testable" in this window
                fb = _plant_folds(Db)
                preds.append(_frame(Db, _fit_predict(X[ok], Db.y.to_numpy(), fb), f"{wname} | {name}", fb))
                continue
            preds.append(_frame(D, _fit_predict(X, y, folds), f"{wname} | {name}", folds))
    # B1-referenced: stress spectrum minus the plant's own mean pre-treatment spectrum
    pre_mean = pd.DataFrame(Xp).groupby(P.plant_id.to_numpy()).mean()
    has = S.plant_id.isin(pre_mean.index).to_numpy()
    Sr = S[has].reset_index(drop=True)
    Xr = Xs[has] - pre_mean.loc[Sr.plant_id].to_numpy()
    fr = _plant_folds(Sr)
    preds.append(_frame(Sr, _fit_predict(Xr, Sr.y.to_numpy(), fr),
                        "stress | B1-referenced (minus own pre-treatment mean)", fr))
    Pdf = pd.concat(preds, ignore_index=True)
    Pdf.to_csv(OUT / "predictions.csv", index=False)

    R = pd.DataFrame([{"analysis": a, **_ci(g)} for a, g in Pdf.groupby("analysis", sort=False)])
    R.to_csv(OUT / "results.csv", index=False)

    # paired contrasts P2 (A - B) and P4 (N0 - A), Holm over the two
    def arm(n):
        return Pdf[Pdf.analysis == f"stress | {n}"]
    con = []
    for lab, a, b in (("P2: A plant-grouped - B leave-one-day-out", "B leave-one-day-out", "A plant-grouped"),
                      ("P4: N0 random rows - A plant-grouped", "A plant-grouped", "N0 random rows")):
        d = paired_boot_diff(arm(a), arm(b), "plant_id", "bed", n_boot=N_BOOT, seed=0)
        p = paired_cluster_permutation(arm(a), arm(b), "plant_id", n_perm=N_PERM, seed=0)
        con.append({"contrast": lab, "delta": d["delta"], "lo": d["lo"], "hi": d["hi"],
                    "p_two_sided": p["p_perm_two_sided"]})
    for lab, a, b in (("A - C deficit-bed held out", "C deficit-bed held out", "A plant-grouped"),):
        d = paired_boot_diff(arm(a), arm(b), "plant_id", "bed", n_boot=N_BOOT, seed=0)
        con.append({"contrast": lab, "delta": d["delta"], "lo": d["lo"], "hi": d["hi"], "p_two_sided": np.nan})
    Cn = pd.DataFrame(con)
    ps = Cn.p_two_sided.iloc[:2].to_numpy()
    o = np.argsort(ps)
    holm = np.empty(2)
    holm[o[0]] = min(1, 2 * ps[o[0]])
    holm[o[1]] = min(1, max(holm[o[0]], ps[o[1]]))
    Cn["p_holm"] = list(holm) + [np.nan]
    Cn.to_csv(OUT / "contrasts.csv", index=False)

    # B5 development: per-day plant-grouped model on that day's rows only
    dev, dev_preds = [], []
    for d in sorted(M.date[keep].unique()):
        D = M[keep & (M.date == d).to_numpy()].reset_index(drop=True)
        if D.y.nunique() < 2 or D.groupby("y").plant_id.nunique().min() < 5:
            continue
        fd = _plant_folds(D)
        prob = _fit_predict(F["plant"][np.flatnonzero(keep & (M.date == d).to_numpy())], D.y.to_numpy(), fd)
        f = _frame(D, prob, d, fd)
        dev_preds.append(f)
        dev.append({"date": d, "window": D.window.iloc[0], **_ci(f)})
    pd.DataFrame(dev).to_csv(OUT / "development_per_day.csv", index=False)
    pd.concat(dev_preds, ignore_index=True).rename(columns={"analysis": "day_model"}).to_csv(
        OUT / "predictions_development_per_day.csv", index=False)

    # D calibration: leave-one-day-out (source-only) per-day tags; oracle threshold = target-informed
    L = arm("B leave-one-day-out")
    cal = []
    for d, g in L.groupby("date"):
        y, p = g.y.to_numpy(), g.prob.to_numpy()
        s, c = cal_slope_intercept(y, p)
        rng = np.random.default_rng(0)
        up = g.plant_id.unique()
        aucs = []
        for _ in range(N_BOOT):
            gi = pd.concat([g[g.plant_id == u] for u in rng.choice(up, len(up))])
            if gi.y.nunique() == 2:
                aucs.append(roc_auc_score(gi.y, gi.prob))
        r = {"date": d, "auc": roc_auc_score(y, p), "auc_lo": np.percentile(aucs, 2.5),
             "auc_hi": np.percentile(aucs, 97.5), "bacc_05": balanced_accuracy_score(y, p >= 0.5),
             "oracle_bacc_TARGET_INFORMED": oracle_bacc(y, p), "true_prev": y.mean(),
             "source_prev": L[L.date != d].y.mean(), "pred_prev_share": float((p >= 0.5).mean()),
             "cal_slope": s, "cal_in_the_large": c}
        r["class"] = classify_domain(pd.Series(r))
        cal.append(r)
    pd.DataFrame(cal).to_csv(OUT / "calibration_per_day.csv", index=False)
    yl, pl = L.y.to_numpy(), L.prob.to_numpy()
    s, c = cal_slope_intercept(yl, pl)
    pd.DataFrame([{"analysis": "stress | B leave-one-day-out (source-only)", "cal_slope": s,
                   "cal_in_the_large": c, "auc": roc_auc_score(yl, pl)}]).to_csv(OUT / "calibration_pooled.csv", index=False)

    # C3 variance partition (descriptive): bed, day, plant-within-bed shares per band, median
    D = M[keep & M.window.isin(["pre", "stress"]).to_numpy()].reset_index(drop=True)
    X = F["plant"][np.flatnonzero(keep & M.window.isin(["pre", "stress"]).to_numpy())]
    shares = []
    for w in ("pre", "stress"):
        m = (D.window == w).to_numpy()
        Xw, Dw = X[m], D[m]
        tot = ((Xw - Xw.mean(0)) ** 2).sum(0)
        out = {}
        for fac in ("bed", "date"):
            mu = pd.DataFrame(Xw).groupby(Dw[fac].to_numpy()).transform("mean").to_numpy()
            out[fac] = ((mu - Xw.mean(0)) ** 2).sum(0) / tot
        mu_p = pd.DataFrame(Xw).groupby(Dw.plant_id.to_numpy()).transform("mean").to_numpy()
        mu_b = pd.DataFrame(Xw).groupby(Dw.bed.to_numpy()).transform("mean").to_numpy()
        out["plant within bed"] = ((mu_p - mu_b) ** 2).sum(0) / tot
        shares.append({"window": w, **{k: float(np.median(v)) for k, v in out.items()}})
    pd.DataFrame(shares).to_csv(OUT / "variance_partition.csv", index=False)
    return {"results": R, "contrasts": Cn}


def _sensor_guide():
    x = RAW / "environmental" / "metadata_rwc_par_en.xlsx"
    G = pd.read_excel(x, sheet_name="Sensor Guide", header=None)
    leaf = G.iloc[2:23, [0, 2, 5]].dropna(subset=[0])
    leaf.columns = ["sensor", "loc", "pin"]
    leaf["sensor"] = leaf.sensor.astype(int)
    leaf["plant_id"] = leaf["loc"].str.replace(" ", "_")
    soil = G.iloc[26:40, [0, 2]].dropna()
    soil.columns = ["sensor", "loc"]
    soil = soil[soil["loc"].astype(str).str.match(r"W\d [A-R]\d")]
    soil["plant_id"] = soil["loc"].str.replace(" ", "_")
    rwc = pd.read_excel(x, sheet_name="RWC").iloc[:, :7].dropna(subset=["plant"])
    rwc["plant_id"] = "W3_" + rwc.plant.astype(str).str.split("_").str[0]
    return leaf, soil, rwc


def instrumented_plants() -> pd.DataFrame:
    """Which drawn plants carry a turgor clip or soil probe, or had a leaf removed for RWC (W3)."""
    leaf, soil, rwc = _sensor_guide()
    rows = []
    for p in selected_plants():
        rows.append({"plant_id": p,
                     "turgor_clip_sensor": ", ".join(map(str, leaf[leaf.plant_id == p].sensor)),
                     "soil_sensor": ", ".join(map(str, soil[soil.plant_id == p].sensor)),
                     "rwc_leaf_sampled_date_DM": ", ".join(map(str, rwc[rwc.plant_id == p].date))})
    A = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    A.to_csv(OUT / "audit_instrumented_plants.csv", index=False)
    return A


def physiology_descriptive() -> pd.DataFrame:
    """B4: turgor-clip change since 2 Sep by bed and day (14-16 h medians; descriptive).
    Higher turgic_value = lower turgor. W1 clips use a different read-out (analog pins), so only
    within-sensor changes are compared."""
    leaf, _, _ = _sensor_guide()
    T = pd.read_parquet(RAW / "environmental" / "leaf_readings.parquet")
    T["sensor"] = T.sensor_number.astype(int)
    T = T.merge(leaf[["sensor", "loc", "pin"]], on="sensor")
    T["bed"], T["date"] = T["loc"].str[:2], T.berlin_timestamp.dt.strftime("%Y_%m_%d")
    d = T[T.berlin_timestamp.dt.hour.between(14, 16)].groupby(["bed", "pin", "sensor", "date"]).turgic_value.median()
    d = d.reset_index()
    base = d[d.date == "2025_09_02"].set_index("sensor").turgic_value
    d["delta_from_2Sep"] = d.turgic_value - d.sensor.map(base)
    B = d[d.date <= "2025_09_15"].groupby(["date", "bed"]).agg(
        sensors=("sensor", "nunique"), median_delta=("delta_from_2Sep", "median"),
        min_delta=("delta_from_2Sep", "min"), max_delta=("delta_from_2Sep", "max")).round(1).reset_index()
    OUT.mkdir(parents=True, exist_ok=True)
    B.to_csv(OUT / "b4_turgor_change_by_bed_day.csv", index=False)
    return B


def posthoc_uncorrected_pre() -> pd.DataFrame:
    """POST-HOC (not in the frozen plan; added after seeing B6-ref). Same window, SNV, model and
    plant-grouped folds, but plant values WITHOUT the flat-field division (raw/255 - dark only).

    Caveat (corrected 2026-12-12): the plant mask is still computed from reference-CORRECTED
    reflectance, so this is not a fully reference-independent pipeline. It shows only that the
    separation persists when the reference division is removed from the extracted values while
    the corrected-image mask is retained. A reference-independent mask (U2) is evaluated in
    sugarbeet_refaware. Labelled exploratory."""
    import imagecodecs

    from plant_stress.data.sugarbeet import NDVI_PLANT, WIN, load_black, reflectance

    M, _ = load()
    black = load_black()
    P = M[M.included & (M.window == "pre")].reset_index(drop=True)
    X = []
    for r in P.itertuples():
        f = RAW / "hsi" / r.plant_id / r.date / r.hour / "hsi_000.jp2"
        meta = json.loads(f.with_suffix(".json").read_text())
        raw = imagecodecs.jpeg2k_decode(f.read_bytes())
        raw = raw if raw.shape[0] == 300 else np.moveaxis(raw, -1, 0)
        wl = np.asarray(meta["wavelengths"], float)
        C = reflectance(raw[:, WIN, WIN], meta, black)
        red, nir = C[(wl >= 660) & (wl <= 680)].mean(0), C[(wl >= 790) & (wl <= 810)].mean(0)
        mask = (nir - red) / np.maximum(nir + red, 1e-6) > NDVI_PLANT          # identical mask
        U = raw[:, WIN, WIN].astype(np.float32) / 255.0 - black[:, None, None]
        band = (wl >= 400) & (wl <= 1000)
        X.append(np.median(U[band][:, mask], axis=1))
    X = _snv(np.asarray(X))
    fp = _plant_folds(P)
    f = _frame(P, _fit_predict(X, P.y.to_numpy(), fp),
               "pre | POST-HOC uncorrected values (reference division removed; corrected-image mask)", fp)
    f.to_csv(OUT / "posthoc_uncorrected_pre_predictions.csv", index=False)
    R = pd.DataFrame([{"analysis": f.analysis.iloc[0], **_ci(f), "status": "post-hoc exploratory",
                       "mask": "NDVI > 0.4 on reference-corrected reflectance (not reference-independent)"}])
    R.to_csv(OUT / "posthoc_uncorrected_pre.csv", index=False)
    return R
