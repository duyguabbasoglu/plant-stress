"""E6 post-review audit (2026-12-12): shared acquisition references.

NOT part of the frozen prospective plan. Added after an independent audit noted that the
plant-grouped folds group only by plant_id, while plants in one bed row share one gray-reference
spectrum per run. This module:
1. assigns stable SHA-256 reference identifiers from the reference spectra in each cube's JSON;
2. reconstructs the exact original folds (same code, seed and environment) and checks that they
   reproduce the saved predictions bit-for-bit;
3. counts exact train/test reference overlap for every original E6 protocol.
The reference-aware sensitivity analyses live in `sugarbeet_refaware.py` (plan frozen before
they were run: docs/preregistration/e6_reference_aware_sensitivity.md).
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

from plant_stress.data.sugarbeet import MIN_PLANT_PX, RAW, SEED
from plant_stress.evaluation import sugarbeet as sb

OUT = sb.OUT


def reference_id(meta: dict) -> str:
    """SHA-256 of the reference spectrum (float64, as stored in DN) and its multiplier."""
    w = np.asarray(meta["reference_spectrum"], np.float64)
    m = np.float64(meta["reference_multiplier"])
    return hashlib.sha256(w.tobytes() + m.tobytes()).hexdigest()


def acquisition_table(M: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per cube in cube_meta.csv order: identifiers needed for dependency audits."""
    if M is None:
        M, _ = sb.load()
    rows = []
    for r in M.itertuples():
        meta = json.loads((RAW / "hsi" / r.plant_id / r.date / r.hour / "hsi_000.json").read_text())
        md = meta.get("metadata", {})
        rows.append({"segment_id": md.get("segment_id"), "row_label": md.get("row_label"),
                     "first_line_timestamp": md.get("first_line_timestamp"),
                     "reference_id": reference_id(meta),
                     "reference_saturated_bands": int((np.asarray(meta["reference_spectrum"]) >= 255).sum())})
    A = pd.concat([M[["sample_id", "plant_id", "bed", "position", "date", "hour", "window", "included", "y"]]
                   .reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    A["row"] = A.position.str[0]
    assert (A.row_label == A.row).all(), "JSON row label disagrees with plant position"
    A["bed_row"] = A.bed + "_" + A.row
    A["acquisition_id"] = A.bed + "|" + A.row + "|" + A.date + "|" + A.hour      # one row scan per run
    A["reference_short"] = A.reference_id.str[:12]
    return A


def original_protocols(M, F):
    """Exactly the (window, analysis) -> (D, X, splits) used in sugarbeet.run_checks."""
    keep = M.included.to_numpy()
    out = {}

    def win(w):
        i = np.flatnonzero(keep & (M.window == w).to_numpy())
        return M.iloc[i].reset_index(drop=True), i

    S, si = win("stress")
    P, pi = win("pre")
    ys = S.y.to_numpy()
    Xs = F["plant"][si]
    ladder = {"N0 random rows": list(StratifiedKFold(5, shuffle=True, random_state=SEED).split(Xs, ys)),
              "A plant-grouped": sb._plant_folds(S), "B leave-one-day-out": sb._lodo(S),
              "C deficit-bed held out": sb._bed_heldout(S),
              "A2-D unseen plant + unseen day": sb._joint(S), "A2-F forward chronological": sb._forward(S)}
    for k, sp in ladder.items():
        out[f"stress | {k}"] = (S, si, Xs, sp)
    for wname, D, idx in (("pre", P, pi), ("stress", S, si)):
        folds = sb._plant_folds(D)
        for name, X in {"spectra (plant pixels)": F["plant"][idx], "B6-ref gray reference only": F["ref"][idx]}.items():
            out[f"{wname} | {name}"] = (D, idx, X, folds)
        ok = (D.n_bg_px >= MIN_PLANT_PX).to_numpy()
        Db = D[ok].reset_index(drop=True)
        out[f"{wname} | B6-bg background only"] = (Db, idx[ok], F["bg"][idx][ok], sb._plant_folds(Db))
    return out


def verify_reproduction(M, F, protos) -> pd.DataFrame:
    """Refit each protocol and compare with the saved predictions (max |diff| of probabilities)."""
    saved = pd.read_csv(OUT / "predictions.csv", dtype={"date": str})
    rows = []
    for name, (D, idx, X, sp) in protos.items():
        prob = sb._fit_predict(X, D.y.to_numpy(), sp)
        f = sb._frame(D, prob, name)
        s = saved[saved.analysis == name]
        m = f.merge(s[["sample_id", "prob"]], on="sample_id", suffixes=("", "_saved"))
        rows.append({"analysis": name, "n_reproduced": len(f), "n_saved": len(s), "n_matched": len(m),
                     "max_abs_prob_diff": float((m.prob - m.prob_saved).abs().max())})
    return pd.DataFrame(rows)


def fold_assignments(protos, A) -> pd.DataFrame:
    rows = []
    for name, (D, idx, X, sp) in protos.items():
        for k, (tr, te) in enumerate(sp):
            for i in te:
                rows.append({"analysis": name, "split_id": k, "sample_id": D.sample_id.iloc[i]})
    Fa = pd.DataFrame(rows)
    return Fa.merge(A[["sample_id", "plant_id", "bed", "row", "date", "hour", "acquisition_id", "reference_id"]],
                    on="sample_id", how="left")


def overlap(protos) -> pd.DataFrame:
    """Per protocol: test rows whose exact reference_id (or bed-row-date) also occurs in that
    fold's training rows. Identical references and bed-row-run groups coincide 1:1 in this subset
    (checked in reference_audit); the bed-row-date proxy is reported separately."""
    rows = []
    for name, (D, idx, X, sp) in protos.items():
        rid, brd = D.reference_id.to_numpy(), (D.bed + D.row + D.date).to_numpy()
        n_te = n_ref = n_brd = 0
        tested = set()
        for tr, te in sp:
            if len(np.unique(D.y.to_numpy()[tr])) < 2:
                continue
            sr, sb_ = set(rid[tr]), set(brd[tr])
            n_te += len(te)
            n_ref += int(np.isin(rid[te], list(sr)).sum())
            n_brd += int(np.isin(brd[te], list(sb_)).sum())
            tested |= set(te)
        rows.append({"analysis": name, "test_rows": n_te,
                     "test_rows_sharing_exact_reference_with_training": n_ref,
                     "share_exact_reference": n_ref / max(n_te, 1),
                     "test_rows_sharing_bed_row_date_with_training": n_brd,
                     "n_folds": len(sp)})
    return pd.DataFrame(rows)


def reference_audit() -> dict[str, pd.DataFrame]:
    M, F = sb.load()
    A = acquisition_table(M)
    M = M.merge(A[["sample_id", "reference_id", "acquisition_id", "row", "bed_row"]], on="sample_id")
    protos = original_protocols(M, F)
    V = verify_reproduction(M, F, protos)
    O = overlap(protos)
    Fa = fold_assignments(protos, A)
    g = A.groupby("reference_id").agg(n_cubes=("sample_id", "size"), beds=("bed", "nunique"),
                                      rows=("row", "nunique"), dates=("date", "nunique"),
                                      hours=("hour", "nunique"), plants=("plant_id", "nunique"))
    h = A.groupby("acquisition_id").reference_id.nunique()
    S = pd.DataFrame([{
        "cubes": len(A), "distinct_reference_ids": A.reference_id.nunique(),
        "distinct_bed_row_run_groups": A.acquisition_id.nunique(),
        "reference_ids_spanning_more_than_one_bed_row_run": int(((g.beds > 1) | (g.rows > 1) | (g.dates > 1) | (g.hours > 1)).sum()),
        "bed_row_run_groups_with_more_than_one_reference": int((h > 1).sum()),
        "reference_ids_shared_by_2plus_drawn_plants": int((g.plants >= 2).sum()),
        "cubes_whose_reference_is_shared_with_another_drawn_plant": int(A.reference_id.map(g.plants).ge(2).sum()),
        "cubes_with_saturated_reference_bands": int((A.reference_saturated_bands > 0).sum()),
        "distinct_bed_rows_in_subset": A.bed_row.nunique(),
    }])
    A.to_csv(OUT / "acquisition_ids.csv", index=False)
    V.to_csv(OUT / "refaudit_reproduction_check.csv", index=False)
    O.to_csv(OUT / "refaudit_original_overlap.csv", index=False)
    Fa.to_csv(OUT / "fold_assignments_original.csv", index=False)
    S.to_csv(OUT / "refaudit_summary.csv", index=False)
    return {"summary": S, "reproduction": V, "overlap": O}
