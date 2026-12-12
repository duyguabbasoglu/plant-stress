"""Consolidation audit: recompute headline numbers from saved predictions (no refitting).

Every headline balanced accuracy quoted in the extension documents is recomputed here directly
from the saved per-row predictions and compared with (a) the stored metric table and (b) the value
quoted in the documents. Output: outputs/tables/consolidation/headline_recompute.csv
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

from plant_stress.utils.common import TABLES

OUT = TABLES / "consolidation"

# id, predictions file, row filter, quoted value in docs (rounded), dataset, boundary
HEADLINES = [
    ("weeds_AS_S0_5way", "shift/predictions_mean_spectrum.csv",
     {"rep": "mean_spectrum", "task": "five_way", "protocol": "S0", "source": "annual_sowthistle", "target": "annual_sowthistle"}, 0.693,
     "weeds (sowthistle)", "random/acquisition"),
    ("weeds_AS_S1_5way", "shift/predictions_mean_spectrum.csv",
     {"rep": "mean_spectrum", "task": "five_way", "protocol": "S1", "source": "annual_sowthistle", "target": "annual_sowthistle"}, 0.473,
     "weeds (sowthistle)", "session held out"),
    ("weeds_LM_S0_5way", "shift/predictions_mean_spectrum.csv",
     {"rep": "mean_spectrum", "task": "five_way", "protocol": "S0", "source": "little_mallow", "target": "little_mallow"}, 0.422,
     "weeds (mallow)", "random/acquisition"),
    ("weeds_LM_S1_5way", "shift/predictions_mean_spectrum.csv",
     {"rep": "mean_spectrum", "task": "five_way", "protocol": "S1", "source": "little_mallow", "target": "little_mallow"}, 0.300,
     "weeds (mallow)", "session held out"),
    ("potato2024_P0", "potato/potato_predictions.csv", {"sensor": "vnir", "task": "water_binary", "protocol": "P0"}, 0.871,
     "potato 2024", "random"),
    ("potato2024_P1", "potato/potato_predictions.csv", {"sensor": "vnir", "task": "water_binary", "protocol": "P1"}, 0.843,
     "potato 2024", "plant"),
    ("potato2024_P2", "potato/potato_predictions.csv", {"sensor": "vnir", "task": "water_binary", "protocol": "P2"}, 0.476,
     "potato 2024", "session"),
    ("potato2024_phys_P2", "potato_physiology/h2_physiology_predictions.csv", {"protocol": "P2"}, 0.638,
     "potato 2024 physiology", "session"),
    ("potato2024_phys_P1", "potato_physiology/h2_physiology_predictions.csv", {"protocol": "P1"}, 0.671,
     "potato 2024 physiology", "plant"),
    ("potato2021_Q0", "potato2021/predictions.csv", {"variant": "vnir|k4|primary47", "protocol": "Q0"}, 0.612, "potato 2021", "random"),
    ("potato2021_Q1", "potato2021/predictions.csv", {"variant": "vnir|k4|primary47", "protocol": "Q1"}, 0.579, "potato 2021", "plant"),
    ("potato2021_Q2", "potato2021/predictions.csv", {"variant": "vnir|k4|primary47", "protocol": "Q2"}, 0.569, "potato 2021", "session"),
    ("potato2021_Q4", "potato2021/predictions.csv", {"variant": "vnir|k4|primary47", "protocol": "Q4"}, 0.584, "potato 2021", "plant+session"),
    ("potato2021_C1", "potato2021/predictions.csv", {"variant": "vnir|k4|primary47", "protocol": "C1"}, 0.599, "potato 2021", "cultivar"),
    ("lettuce_spec_LR", "lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "spectra", "protocol": "L-R"}, 0.791,
     "lettuce", "random"),
    ("lettuce_spec_LE", "lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "spectra", "protocol": "L-E"}, 0.718,
     "lettuce", "growout"),
    ("lettuce_met_LE", "lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "metabolome", "protocol": "L-E"}, 0.876,
     "lettuce metabolome", "growout"),
    ("lettuce_rna_LE", "lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "rna", "protocol": "L-E"}, 0.877,
     "lettuce RNA", "growout"),
    ("lettuce_DAT0_LR", "lettuce/predictions.csv", {"analysis": "L3_DAT0", "protocol": "L-R"}, 0.648, "lettuce DAT 0", "random"),
    ("lettuce_DAT0_LE", "lettuce/predictions.csv", {"analysis": "L3_DAT0", "protocol": "L-E"}, 0.778, "lettuce DAT 0", "growout"),
    ("maize_MP", "maize_vib/predictions.csv", {"analysis": "day5", "protocol": "M-P"}, 0.859, "maize", "plant"),
    ("maize_MW", "maize_vib/predictions.csv", {"analysis": "day5", "protocol": "M-W"}, 0.810, "maize", "week"),
    ("maize_MWP", "maize_vib/predictions.csv", {"analysis": "day5", "protocol": "M-WP"}, 0.781, "maize", "plant+week"),
    ("maize_MG", "maize_vib/predictions.csv", {"analysis": "day5", "protocol": "M-G"}, 0.777, "maize", "genotype"),
    ("maize_MX", "maize_vib/predictions.csv", {"analysis": "tf2dr", "protocol": "M-X"}, 0.613, "maize", "experiment"),
    ("maize_M0", "maize_vib/predictions.csv", {"analysis": "day0", "protocol": "M-0"}, 0.360, "maize day 0", "plant"),
]


def _filter(df: pd.DataFrame, flt: dict) -> pd.DataFrame:
    m = np.ones(len(df), bool)
    for k, v in flt.items():
        m &= (df[k].astype(str) == str(v)).to_numpy()
    return df[m]


def recompute_headlines() -> pd.DataFrame:
    from plant_stress.evaluation.stats import boot_ci

    os.makedirs(OUT, exist_ok=True)
    cache, rows = {}, []
    for hid, f, flt, quoted, ds, boundary in HEADLINES:
        if f not in cache:
            cache[f] = pd.read_csv(TABLES / f)
        Q = _filter(cache[f], flt)
        assert len(Q), hid
        dup = int(Q.sample_id.duplicated().sum()) if "sample_id" in Q else 0
        b = balanced_accuracy_score(Q.y_true.astype(str), Q.y_pred.astype(str))
        unit = next((c for c in ("plant_id", "pot") if c in Q), "sample_id")  # weeds: no plant IDs, row-level CI
        ci = boot_ci(Q.assign(y_true=Q.y_true.astype(str), y_pred=Q.y_pred.astype(str)), unit, seed=0)
        rows.append({"id": hid, "dataset": ds, "boundary": boundary, "n_rows": len(Q), "duplicate_test_rows": dup,
                     "ci_unit": unit, "ci_lo": ci["lo"], "ci_hi": ci["hi"],
                     "bacc_recomputed": b, "bacc_quoted": quoted, "abs_diff": abs(round(b, 3) - quoted),
                     "match": abs(round(b, 3) - quoted) < 0.0015, "source": f})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "headline_recompute.csv", index=False)
    return R


# (predictions file, filter, protocol, unit column that must not cross folds, column that must be constant within a fold)
STRUCTURE_CHECKS = [
    ("potato/potato_predictions.csv", {"sensor": "vnir", "task": "water_binary"}, "P1", "plant_id", None),
    ("potato/potato_predictions.csv", {"sensor": "vnir", "task": "water_binary"}, "P2", None, "session_date"),
    ("potato_physiology/h2_physiology_predictions.csv", {}, "P1", "plant_id", None),
    ("potato_physiology/h2_physiology_predictions.csv", {}, "P2", None, "session"),
    ("potato2021/predictions.csv", {"variant": "vnir|k4|primary47"}, "Q1", "plant_id", None),
    ("potato2021/predictions.csv", {"variant": "vnir|k4|primary47"}, "Q2", None, "session"),
    ("potato2021/predictions.csv", {"variant": "vnir|k4|primary47"}, "Q4", None, "session"),
    ("potato2021/predictions.csv", {"variant": "vnir|k4|primary47"}, "C1", None, "cultivar"),
    ("lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "spectra"}, "L-E", None, "exp"),
    ("lettuce/predictions.csv", {"analysis": "L1L2_DAT5_14", "modality": "spectra"}, "L-W", None, "exp"),
    ("maize_vib/predictions.csv", {"analysis": "day5"}, "M-P", "pot", None),
    ("maize_vib/predictions.csv", {"analysis": "day5"}, "M-W", None, "week_block"),
    ("maize_vib/predictions.csv", {"analysis": "day5"}, "M-WP", None, "week_block"),
    ("maize_vib/predictions.csv", {"analysis": "day5"}, "M-G", None, "genotype"),
    ("maize_vib/predictions.csv", {"analysis": "day0"}, "M-0", "pot", None),
]


def structure_checks() -> pd.DataFrame:
    """Leakage checks that need only the saved predictions: a grouped unit must appear in exactly
    one test fold, a held-out group must be the only group in its fold, and every row is predicted
    exactly once per protocol. (Train/test disjointness itself is asserted at fit time by
    check_split; these checks confirm the saved outputs are consistent with it.)"""
    rows = []
    for f, flt, prot, unit, const in STRUCTURE_CHECKS:
        Q = _filter(pd.read_csv(TABLES / f), {**flt, "protocol": prot})
        once = not Q.sample_id.duplicated().any()
        ok_unit = True if unit is None else bool((Q.groupby(unit).split_id.nunique() == 1).all())
        ok_const = True if const is None else bool((Q.groupby("split_id")[const].nunique() == 1).all())
        rows.append({"source": f, "filter": str(flt), "protocol": prot, "n": len(Q), "each_row_once": once,
                     "unit_in_one_fold": ok_unit, "one_group_per_fold": ok_const, "pass": once and ok_unit and ok_const})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "leakage_structure_checks.csv", index=False)
    return R


# --------------------------------------------------------------------------------------------
# E2 / Potato-CV: Krka plant-count discrepancy (29 KK plants in all sessions vs 28 planted)
# --------------------------------------------------------------------------------------------
def krka_leave_one_out() -> pd.DataFrame:
    """Sensitivity analysis decided by design, not by performance: the article reports 14 Krka
    control plants, the archive has 15 (KK-K-01..15), and which one is extra cannot be determined.
    Each of the 15 is dropped in turn and R1 (Q1 - Q2) is recomputed with the frozen nested
    pipeline (VNIR, K = 4, primary set). Output: outputs/tables/consolidation/krka_loo.csv"""
    from plant_stress.data.potato2021 import load_potato2021
    from plant_stress.evaluation.potato2021 import check_split, enumerate_splits, fit_select_predict
    from plant_stress.evaluation.protocols import candidate_configs
    from plant_stress.evaluation.stats import paired_boot_diff
    from plant_stress.utils.common import SEED

    os.makedirs(OUT, exist_ok=True)
    md0, X0, _ = load_potato2021("vnir", k=4, primary=True)
    configs = candidate_configs()
    rows = []
    kk_k = sorted(md0.plant_id[md0.plant_id.str.startswith("KK-K-")].unique())
    for drop in kk_k:
        keep = (md0.plant_id != drop).to_numpy()
        md, X = md0[keep].reset_index(drop=True), X0[keep]
        y, plants, sess = md.water.to_numpy(), md.plant_id.to_numpy(), md.session.to_numpy()
        preds = {}
        for protocol, sid, tr, te, inner in enumerate_splits(md):
            if protocol not in ("Q1", "Q2"):
                continue
            check_split(md, protocol, tr, te)
            pred = fit_select_predict(X, y, plants, sess, tr, te, inner, SEED, configs)[0]
            preds.setdefault(protocol, []).append(pd.DataFrame({"sample_id": md.sample_id.to_numpy()[te], "plant_id": plants[te],
                                                                "session": sess[te], "y_true": y[te], "y_pred": pred}))
        P1, P2 = pd.concat(preds["Q1"]), pd.concat(preds["Q2"])
        d = paired_boot_diff(P2, P1, "plant_id", "session", seed=SEED)  # bacc(Q1) - bacc(Q2)
        rows.append({"dropped": drop, "n_rows": len(md), "bacc_Q1": balanced_accuracy_score(P1.y_true, P1.y_pred),
                     "bacc_Q2": balanced_accuracy_score(P2.y_true, P2.y_pred), "R1_delta": d["delta"], "R1_lo": d["lo"], "R1_hi": d["hi"]})
        print(rows[-1], flush=True)
        pd.DataFrame(rows).to_csv(OUT / "krka_loo.csv", index=False)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------
# E2 / Potato-CV: deviation D1 (first 8 of 64 raster lines) vs full tiles
# --------------------------------------------------------------------------------------------
FULLDIR_NAME = "fulltile_check"  # under data/external/potato2021/data/ (git-ignored)


def _strip_stats(cube):
    """Per-strip (8 raster lines each) plant-pixel mean, std and pixel count, plus whole tile."""
    from plant_stress.data.potato2021 import tile_stats

    out = {"full": tile_stats(cube)}
    for k in range(8):
        out[f"strip{k}"] = tile_stats(cube[8 * k: 8 * (k + 1)])
    return out


def fetch_fulltile_sample(per_cell: int = 2, n_workers: int = 12) -> None:
    """Fetch complete tiles (CRC-verified) for a seed-fixed sample of the 969 selected tiles:
    `per_cell` per cultivar x treatment x session cell, drawn without reference to any result."""
    import time
    from concurrent.futures import ThreadPoolExecutor, as_completed

    import requests

    from plant_stress.data.potato2021 import RAW2021, _fetch_tile

    d = RAW2021 / FULLDIR_NAME
    os.makedirs(d, exist_ok=True)
    S = pd.read_csv(RAW2021 / "tile_selection.csv")
    S = S[S.in_all_sessions] if "in_all_sessions" in S else S
    rng = np.random.default_rng(20261209)
    idx = [i for _, g in S.groupby(["cultivar", "treatment", "session"])
           for i in g.index[rng.choice(len(g), min(per_cell, len(g)), replace=False)]]
    pick = S.loc[sorted(idx)]
    pick.to_csv(d / "sample.csv", index=False)
    todo = [r for r in pick.itertuples(index=False) if not (d / f"{r.member.replace('/', '_')}.npz").exists()]

    def work(r):
        cube = _fetch_tile(r, requests.Session(), n_lines=64)
        st = _strip_stats(cube)
        np.savez(d / f"{r.member.replace('/', '_')}.npz",
                 **{f"{k}_{v}": st[k][v] for k in st for v in ("mean", "std", "n_plant_px")})
        return r.member

    t0 = time.time()
    with ThreadPoolExecutor(n_workers) as ex:
        for i, f in enumerate(as_completed([ex.submit(work, r) for r in todo]), 1):
            f.result()
            if i % 5 == 0 or i == len(todo):
                print(f"{i}/{len(todo)} full tiles, {time.time() - t0:.0f} s", flush=True)


# --------------------------------------------------------------------------------------------
# E3 / Lettuce: what the bank metadata can and cannot separate (POST-HOC, fixed model)
# --------------------------------------------------------------------------------------------
def _fixed_lr():
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000))


def _cv_bacc(X, y, folds):
    pred = np.empty(len(y), dtype=object)
    for tr, te in folds:
        pred[te] = _fixed_lr().fit(X[tr], y[tr]).predict(X[te])
    return balanced_accuracy_score(y, pred.astype(str))


def lettuce_design_checks(n_perm: int = 500, seed: int = 0) -> pd.DataFrame:
    """POST-HOC design checks on the lettuce supplement (not in the frozen E3 plan).

    Facts from the article: each of 4 banks held 6 control + 6 drought plants, trays alternated.
    The spectra tab's B_levels records which banks' spectra were summarised into a sample record
    (README), not a plant's physical position. Checks:
    (1) metadata-only baseline: bank-membership multi-hot + number of banks -> treatment;
    (2) DAT 0 spectra: random-split accuracy, unrestricted permutation null and a null restricted
        to permutations within experiment x bank-set strata;
    (3) controls only (no treatment contrast): do spectra predict the number of contributing banks?
    All with a fixed L2 logistic regression and stratified 5-fold CV (seeded)."""
    from sklearn.model_selection import StratifiedKFold

    from plant_stress.data.lettuce import RAW, load_lettuce

    meta, mods, _ = load_lettuce()
    S = pd.read_excel(RAW / "mmc4.xlsx", "HSI_Reflectance_Spectra_Median")[["sample_id", "n_B", "B_levels"]]
    meta = meta.merge(S, on="sample_id", how="left")
    B = np.column_stack([meta.B_levels.str.contains(f"B{k}").to_numpy() for k in (1, 2, 3, 4)] +
                        [meta.n_B.to_numpy()]).astype(float)
    X = mods["spectra"]
    rng = np.random.default_rng(seed)
    rows = []

    def folds_for(y, strat, k=5):
        k = int(min(k, np.min(np.unique(strat, return_counts=True)[1])))
        return list(StratifiedKFold(k, shuffle=True, random_state=seed).split(np.zeros(len(y)), strat))

    for label, mask in (("DAT0", meta.dat == 0), ("DAT5+14", meta.dat > 0)):
        m = mask.to_numpy()
        y = meta.treatment.to_numpy()[m]
        strat = (meta.exp.astype(str) + "_" + meta.treatment).to_numpy()[m]
        F = folds_for(y, strat)
        rows.append({"check": "metadata-only baseline (bank multi-hot + n_B)", "set": label, "n": int(m.sum()),
                     "value": _cv_bacc(B[m], y, F), "null_mean": np.nan, "null_p": np.nan})
        rows.append({"check": "spectra, fixed LR, stratified 5-fold", "set": label, "n": int(m.sum()),
                     "value": _cv_bacc(X[m], y, F), "null_mean": np.nan, "null_p": np.nan})
        if label == "DAT0":
            obs = rows[-1]["value"]
            cell = (meta.exp.astype(str) + "_" + meta.B_levels).to_numpy()[m]
            mixed = pd.Series(y).groupby(cell).nunique().gt(1)
            share_mixed = float(pd.Series(cell).map(mixed).mean())
            for kind in ("unrestricted", "within experiment x bank set"):
                null = []
                for _ in range(n_perm):
                    if kind == "unrestricted":
                        yp = rng.permutation(y)
                    else:
                        yp = y.copy()
                        for c in np.unique(cell):
                            i = np.flatnonzero(cell == c)
                            yp[i] = rng.permutation(y[i])
                    null.append(_cv_bacc(X[m], yp, F))
                null = np.asarray(null)
                rows.append({"check": f"DAT0 spectra permutation null ({kind})", "set": label, "n": int(m.sum()),
                             "value": obs, "null_mean": float(null.mean()), "null_p": float((null >= obs).mean()),
                             "note": f"share of rows in treatment-mixed strata = {share_mixed:.2f}" if kind != "unrestricted" else ""})
    # (3) controls only: spectra -> number of contributing banks
    for label, mask in (("controls DAT0", (meta.dat == 0) & (meta.treatment == "Control")),
                        ("controls all DAT", meta.treatment == "Control")):
        m = mask.to_numpy()
        yb = np.where(meta.n_B.to_numpy()[m] > 1, "two_banks", "one_bank")
        F = folds_for(yb, yb)
        obs = _cv_bacc(X[m], yb, F)
        null = np.asarray([_cv_bacc(X[m], rng.permutation(yb), F) for _ in range(n_perm)])
        rows.append({"check": "spectra -> number of banks summarised (controls only)", "set": label, "n": int(m.sum()),
                     "value": obs, "null_mean": float(null.mean()), "null_p": float((null >= obs).mean()),
                     "note": f"one_bank={int((yb == 'one_bank').sum())}, two_banks={int((yb == 'two_banks').sum())}"})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "lettuce_design_checks.csv", index=False)
    return R


def lettuce_metadata_vs_spectra(seed: int = 0) -> pd.DataFrame:
    """POST-HOC (independent review, 2026-12-10): metadata-only vs spectral models under IDENTICAL
    boundaries. Boundaries: (a) growout held out (leave-one-experiment-out, the E3 protocol L-E);
    (b) stratified 5-fold within the pooled data. Same fixed L2 logistic regression and the same
    folds for both feature sets. Metadata = bank-membership multi-hot + number of banks summarised
    (record structure, not biology). Canonical nested L-E results for all modalities are joined for
    reference from outputs/tables/lettuce/metrics.csv."""
    from sklearn.model_selection import StratifiedKFold

    from plant_stress.data.lettuce import RAW, load_lettuce

    meta, mods, _ = load_lettuce()
    S = pd.read_excel(RAW / "mmc4.xlsx", "HSI_Reflectance_Spectra_Median")[["sample_id", "n_B", "B_levels"]]
    meta = meta.merge(S, on="sample_id", how="left")
    B = np.column_stack([meta.B_levels.str.contains(f"B{k}").to_numpy() for k in (1, 2, 3, 4)] +
                        [meta.n_B.to_numpy()]).astype(float)
    X = mods["spectra"]
    feats = {"metadata only (bank multi-hot + n_B)": B, "spectra (172 bands)": X,
             "spectra + metadata": np.column_stack([X, B])}
    rows = []
    for label, mask in (("DAT0", meta.dat == 0), ("DAT5+14", meta.dat > 0), ("all DAT", meta.dat >= 0)):
        m = mask.to_numpy()
        y = meta.treatment.to_numpy()[m]
        ex = meta.exp.astype(str).to_numpy()[m]
        strat = np.char.add(ex.astype(str), y.astype(str))
        k = int(min(5, np.min(np.unique(strat, return_counts=True)[1])))
        bounds = {"growout held out (L-E)": [(np.flatnonzero(ex != e), np.flatnonzero(ex == e)) for e in np.unique(ex)],
                  "stratified 5-fold (pooled)": list(StratifiedKFold(k, shuffle=True, random_state=seed)
                                                     .split(np.zeros(len(y)), strat))}
        for bname, F in bounds.items():
            for fname, Z in feats.items():
                rows.append({"set": label, "boundary": bname, "features": fname, "n": int(m.sum()),
                             "bacc_fixed_lr": _cv_bacc(Z[m], y, F)})
    R = pd.DataFrame(rows)
    R["status"] = "post-hoc; fixed LR; record structure and treatment not separable in DAT0/DAT5 of exp 7-8"
    R.to_csv(OUT / "lettuce_metadata_vs_spectra.csv", index=False)
    return R


def snv(v):
    return (v - v.mean()) / v.std()


def _snv_rows(A):
    return (A - A.mean(1, keepdims=True)) / A.std(1, keepdims=True)


def prefix_vs_full() -> dict:
    """Compare the 8-line prefix (strip 0) with the full tile on the seed-fixed full-tile sample.

    Outputs (outputs/tables/consolidation/):
      prefix_full_tiles.csv      per tile: pixel counts, shape correlation, relative MAD (raw), SNV RMSE,
                                 within-tile std ratio, strip-0 vs other-strips distance
      prefix_full_wavelength.csv per band: mean signed and absolute relative error (raw reflectance)
      prefix_full_strata.csv     by cultivar / treatment / session
      prefix_full_contrast.csv   drought - control mean SNV difference per session: full vs prefix
      prefix_full_scores.csv     a fixed classifier trained on the E2 prefix plant-session features:
                                 tile scores from full vs prefix spectra (agreement)"""
    from plant_stress.data.potato2021 import RAW2021, load_potato2021

    d = RAW2021 / FULLDIR_NAME
    S = pd.read_csv(d / "sample.csv")
    lo, hi = 5, 155  # the 150 VNIR bands used in E2
    rows, specs = [], []
    for r in S.itertuples(index=False):
        z = np.load(d / f"{r.member.replace('/', '_')}.npz")
        if int(z["strip0_n_plant_px"]) == 0 or int(z["full_n_plant_px"]) == 0:
            rows.append({"member": r.member, "cultivar": r.cultivar, "treatment": r.treatment, "session": r.session,
                         "px_full": int(z["full_n_plant_px"]), "px_prefix": int(z["strip0_n_plant_px"])})
            continue
        f, p = z["full_mean"][lo:hi], z["strip0_mean"][lo:hi]
        others = [z[f"strip{k}_mean"][lo:hi] for k in range(1, 8) if int(z[f"strip{k}_n_plant_px"]) > 0]
        d_other = np.median([np.sqrt(np.mean((snv(o) - snv(f)) ** 2)) for o in others]) if others else np.nan
        rows.append({"member": r.member, "cultivar": r.cultivar, "treatment": r.treatment, "session": r.session,
                     "px_full": int(z["full_n_plant_px"]), "px_prefix": int(z["strip0_n_plant_px"]),
                     "r_shape": np.corrcoef(f, p)[0, 1], "rel_mad_raw": np.mean(np.abs(p - f)) / np.mean(np.abs(f)),
                     "rel_bias_raw": np.mean(p - f) / np.mean(np.abs(f)), "rmse_snv_prefix": np.sqrt(np.mean((snv(p) - snv(f)) ** 2)),
                     "rmse_snv_other_strips_median": d_other,
                     "std_ratio_prefix_full": float(np.median(z["strip0_std"][lo:hi] / np.maximum(z["full_std"][lo:hi], 1e-9)))})
        specs.append((r.cultivar, r.treatment, r.session, f, p))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "prefix_full_tiles.csv", index=False)
    F = np.array([s[3] for s in specs]); P = np.array([s[4] for s in specs])
    W = pd.DataFrame({"band": np.arange(lo, hi), "rel_err_signed": ((P - F) / np.abs(F)).mean(0),
                      "rel_err_abs": (np.abs(P - F) / np.abs(F)).mean(0)})
    W.to_csv(OUT / "prefix_full_wavelength.csv", index=False)
    St = pd.concat([T.groupby(k)[["r_shape", "rel_mad_raw", "rel_bias_raw", "rmse_snv_prefix", "std_ratio_prefix_full"]]
                    .median().assign(stratum=k).reset_index().rename(columns={k: "level"}) for k in ("cultivar", "treatment", "session")])
    St.to_csv(OUT / "prefix_full_strata.csv", index=False)
    meta = pd.DataFrame([s[:3] for s in specs], columns=["cultivar", "treatment", "session"])
    Fs, Ps = _snv_rows(F), _snv_rows(P)
    C = []
    for s in sorted(meta.session.unique()):
        i_d = ((meta.session == s) & (meta.treatment == "S")).to_numpy(); i_c = ((meta.session == s) & (meta.treatment == "K")).to_numpy()
        if i_d.sum() and i_c.sum():
            df_, dp_ = Fs[i_d].mean(0) - Fs[i_c].mean(0), Ps[i_d].mean(0) - Ps[i_c].mean(0)
            C.append({"session": s, "n_drought_tiles": int(i_d.sum()), "n_control_tiles": int(i_c.sum()),
                      "r_contrast_full_vs_prefix": np.corrcoef(df_, dp_)[0, 1], "norm_ratio_prefix_full": np.linalg.norm(dp_) / np.linalg.norm(df_)})
    pd.DataFrame(C).to_csv(OUT / "prefix_full_contrast.csv", index=False)
    md, Xp, _ = load_potato2021("vnir", k=4, primary=True)
    m = _fixed_lr().fit(Xp, md.water.to_numpy())
    sf, sp = m.decision_function(Fs), m.decision_function(Ps)
    Sc = pd.DataFrame({"score_full": sf, "score_prefix": sp, "treatment": meta.treatment, "session": meta.session})
    Sc.to_csv(OUT / "prefix_full_scores.csv", index=False)
    from scipy.stats import spearmanr
    summary = {"n_tiles": len(T), "n_with_plant_px_in_prefix": len(specs),
               "r_shape_median": T.r_shape.median(), "r_shape_min": T.r_shape.min(),
               "rel_mad_raw_median": T.rel_mad_raw.median(), "rel_bias_raw_median": T.rel_bias_raw.median(),
               "rmse_snv_prefix_median": T.rmse_snv_prefix.median(), "rmse_snv_other_strips_median": T.rmse_snv_other_strips_median.median(),
               "std_ratio_median": T.std_ratio_prefix_full.median(),
               "score_spearman": spearmanr(sf, sp).statistic, "score_sign_agreement": float(np.mean(np.sign(sf) == np.sign(sp)))}
    pd.Series(summary).to_csv(OUT / "prefix_full_summary.csv", header=["value"])
    return summary


# --------------------------------------------------------------------------------------------
# E4 / Maize: day-0 anomaly audit (checks declared before running; no tuning toward an explanation)
# --------------------------------------------------------------------------------------------
def maize_day0_audit(n_perm: int = 300, seed: int = 0) -> pd.DataFrame:
    """(a) fixed L2-LR with the same pot-grouped folds as M-0 (is the inversion model-specific?);
    (b) permutation nulls for (a): pots permuted within genotype (as in the post-hoc E4 check) and,
        stricter, within genotype x first day-0 date (acquisition-date exchangeability);
    (c) the same fixed model with each pot represented once (first day-0 image), removing the
        9 pots coded day 0 on two dates."""
    from sklearn.model_selection import StratifiedGroupKFold

    from plant_stress.data.maize_vib import load_maize
    from plant_stress.utils.common import SEED

    m0, X0, _ = load_maize("TF", day=0)
    rng = np.random.default_rng(seed)
    rows = []

    def run(meta, X, label):
        pots = meta.pot.to_numpy()
        y = meta.treatment.to_numpy()
        strat = meta.genotype.to_numpy() + "_" + y
        F = list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(y)), strat, pots))
        obs = _cv_bacc(X, y, F)
        pl = meta.drop_duplicates("pot").set_index("pot")
        first_date = meta.groupby("pot").date.min()
        for kind, key in (("within genotype", pl.genotype),
                          ("within genotype x first day-0 date", pl.genotype + "_" + first_date.reindex(pl.index).astype(str))):
            null = []
            for _ in range(n_perm):
                lab = pl.treatment.groupby(key).transform(lambda s: rng.permutation(s.to_numpy()))
                null.append(_cv_bacc(X, meta.pot.map(lab).to_numpy(), F))
            null = np.asarray(null)
            rows.append({"set": label, "n_rows": len(y), "n_pots": meta.pot.nunique(), "null": kind, "bacc_fixed_lr": obs,
                         "null_mean": null.mean(), "null_2.5": np.percentile(null, 2.5), "null_97.5": np.percentile(null, 97.5),
                         "p_lower": float((null <= obs).mean())})

    run(m0, X0, "all day-0 rows")
    first = m0.sort_values("date").groupby("pot").head(1).index
    run(m0.loc[first].reset_index(drop=True), X0[first], "one row per pot (first day-0 date)")
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "maize_day0_audit.csv", index=False)
    return R


# --------------------------------------------------------------------------------------------
# E1 / Potato-NW: modality vs dimensionality (POST-HOC, fixed models, no selection on test)
# --------------------------------------------------------------------------------------------
def e1_dimension_matched() -> pd.DataFrame:
    """Is the physiology advantage under unseen sessions a modality difference or a capacity
    (3 features vs 160 bands) difference? Spectra are reduced to 3 dimensions *inside each training
    fold* (PCA-3, or the 3 bands with the largest training-fold ANOVA F), then the same fixed L2-LR
    used for physiology is applied. P2 = leave-one-session-out; P1 = plant-grouped 5-fold."""
    from sklearn.decomposition import PCA
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.pipeline import make_pipeline

    from plant_stress.evaluation.potato_physiology import TRAITS, joined
    from plant_stress.evaluation.stats import boot_ci
    from plant_stress.utils.common import SEED

    J, X = joined("vnir")
    y = J.water_binary.astype(str).to_numpy()
    P = J[list(TRAITS)].to_numpy(float)
    feats = {"physiology (3 traits)": (P, None), "spectra (160 bands)": (X, None),
             "spectra PCA-3 (train-fold)": (X, lambda: PCA(3)), "spectra top-3 F bands (train-fold)": (X, lambda: SelectKBest(f_classif, k=3))}
    sess, plants = J.session.to_numpy(), J.plant_id.to_numpy()
    splits = {"P2": [(np.flatnonzero(sess != s), np.flatnonzero(sess == s)) for s in (1, 2, 3)],
              "P1": list(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(np.zeros(len(y)), y + "_" + sess.astype(str), plants))}
    rows = []
    for proto, F in splits.items():
        for name, (Z, red) in feats.items():
            pred = np.empty(len(y), dtype=object)
            for tr, te in F:
                m = make_pipeline(red(), _fixed_lr()) if red else _fixed_lr()
                pred[te] = m.fit(Z[tr], y[tr]).predict(Z[te])
            df = pd.DataFrame({"plant_id": plants, "session": sess, "y_true": y, "y_pred": pred.astype(str)})
            ci = boot_ci(df, "plant_id", "session", seed=SEED)
            rows.append({"protocol": proto, "features": name, "bacc": ci["point"], "lo": ci["lo"], "hi": ci["hi"]})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "e1_dimension_matched.csv", index=False)
    return R
