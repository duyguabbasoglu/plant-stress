"""Summarise shift-protocol predictions for one representation.

Reads outputs/tables/shift/predictions_<rep>.csv and writes:

  shift_metrics_<rep>.csv     per (task, protocol, direction, date/variant) metrics + two CIs
  shift_ladder_<rep>.csv      target rows at shared dates, L0..L3 on identical rows (+ S5)
  shift_paired_<rep>.csv      paired bootstrap deltas (S1->S2, S2->S3, S2m->S3)
  source_validity_<rep>.csv   FIRST, bootstrap-based validity criterion. Superseded by the
                              permutation test (src/plant_stress/evaluation/validity.py); retained for
                              transparency (docs/preregistration/source_validity_criterion.md)
  exploratory_best_<rep>.csv  target-SELECTED best config (supplementary only)

CI columns
  ci_acq_*   acquisitions resampled within test session (plant-level within a date)
  ci_ses_*   cluster bootstrap over test sessions (coarse)
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd

from plant_stress.evaluation.protocols import SHARED_DATES, SHORT
from plant_stress.evaluation.stats import boot_ci, metrics, paired_boot_diff
from plant_stress.utils.common import SEED, TABLES_SHIFT

D = TABLES_SHIFT
NB = 2000


def summarise_group(df: pd.DataFrame, labels) -> dict:
    m = metrics(df.y_true, df.y_pred, labels)
    a = boot_ci(df, "sample_id", "session_date", n_boot=NB, seed=SEED)
    out = {**m, "ci_acq_lo": a["lo"], "ci_acq_hi": a["hi"]}
    if df.session_date.nunique() > 1:
        s = boot_ci(df, "session_date", None, n_boot=NB, seed=SEED)
        out.update(ci_ses_lo=s["lo"], ci_ses_hi=s["hi"])
    else:
        out.update(ci_ses_lo=np.nan, ci_ses_hi=np.nan)
    f = boot_ci(df, "sample_id", "session_date", metric="macro_f1", n_boot=500, seed=SEED)
    out.update(f1_ci_lo=f["lo"], f1_ci_hi=f["hi"])
    return out


def direction(r) -> str:
    return SHORT[r["source"]] if r["source"] == r["target"] else f"{SHORT[r['source']]}->{SHORT[r['target']]}"


def summarise(rep: str = "mean_spectrum") -> None:
    P = pd.read_csv(os.path.join(D, f"predictions_{rep}.csv"), dtype={"target_date": str, "excluded_date": str, "variant": str})
    P = P.fillna({"target_date": "", "excluded_date": "", "variant": ""})
    P["direction"] = P.apply(direction, axis=1)
    rows = []

    for task, T in P.groupby("task"):
        labels = sorted(T.y_true.unique())
        for proto, Q in T.groupby("protocol"):
            for dirn, R in Q.groupby("direction"):
                if proto in ("S0", "S0p", "S1", "S5"):
                    rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": "pooled",
                                 **summarise_group(R, labels)})
                    if proto in ("S1", "S5"):
                        for d, Rd in R.groupby("session_date"):
                            rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": f"date={d}",
                                         **summarise_group(Rd, labels)})
                elif proto == "S4":
                    for sid, Rk in R.groupby("split_id"):
                        rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": sid.split("_", 1)[1],
                                     **summarise_group(Rk, labels)})
                elif proto in ("S2", "S3"):
                    rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": "pooled_shared_dates",
                                 **summarise_group(R, labels)})
                    for d, Rd in R.groupby("target_date"):
                        rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": f"date={d}",
                                     **summarise_group(Rd, labels)})
                elif proto == "S2m":
                    for (d, v), Rv in R.groupby(["target_date", "variant"]):
                        rows.append({"task": task, "protocol": proto, "direction": dirn, "scope": f"date={d}|{v}",
                                     **summarise_group(Rv, labels)})
    M = pd.DataFrame(rows)
    M.insert(0, "rep", rep)
    M.to_csv(os.path.join(D, f"shift_metrics_{rep}.csv"), index=False)

    # ---------------- ladder on identical target rows ----------------
    ladder, paired = [], []
    for task, T in P.groupby("task"):
        labels = sorted(T.y_true.unique())
        for src, tgt in [("annual_sowthistle", "little_mallow"), ("little_mallow", "annual_sowthistle")]:
            dirn = f"{SHORT[src]}->{SHORT[tgt]}"
            shared = T.session_date.isin(SHARED_DATES)
            L = {
                "L0_same_species_random(S0)": T[(T.protocol == "S0") & (T.target == tgt) & shared],
                "L1_same_species_unseen_session(S1)": T[(T.protocol == "S1") & (T.target == tgt) & shared],
                "L2_cross_species_shared_date(S2)": T[(T.protocol == "S2") & (T.direction == dirn)],
                "L3_cross_species_unseen_date(S3)": T[(T.protocol == "S3") & (T.direction == dirn)],
                "L4_full_cross_species_domain(S5)": T[(T.protocol == "S5") & (T.direction == dirn)],
            }
            for lvl, R in L.items():
                ladder.append({"rep": rep, "task": task, "direction": dirn, "target_species": SHORT[tgt], "level": lvl,
                               **summarise_group(R, labels)})
            s2m = T[(T.protocol == "S2m") & (T.direction == dirn)]
            ladder.append({"rep": rep, "task": task, "direction": dirn, "target_species": SHORT[tgt],
                           "level": "L2m_cross_species_shared_date_size_matched(S2m, mean over drop choices)",
                           "n": len(s2m) // max(s2m.variant.nunique(), 1),
                           "bacc": float(np.mean([metrics(g.y_true, g.y_pred, labels)["bacc"]
                                                  for _, g in s2m.groupby(["variant"])])) if len(s2m) else np.nan})
            # paired contrasts on identical rows
            for a, b, nm in [("L1_same_species_unseen_session(S1)", "L2_cross_species_shared_date(S2)", "species_shift_S1_to_S2"),
                             ("L2_cross_species_shared_date(S2)", "L3_cross_species_unseen_date(S3)", "date_removal_S2_to_S3"),
                             ("L0_same_species_random(S0)", "L1_same_species_unseen_session(S1)", "temporal_S0_to_S1")]:
                r = paired_boot_diff(L[a], L[b], unit="sample_id", strata="session_date", n_boot=NB, seed=SEED)
                paired.append({"rep": rep, "task": task, "direction": dirn, "contrast": nm, **r})
            # size-matched: per drop-choice paired delta S2m -> S3 (only rows at that variant's date)
            s3 = L["L3_cross_species_unseen_date(S3)"]
            for (d, v), g in s2m.groupby(["target_date", "variant"]):
                r = paired_boot_diff(g, s3[s3.target_date == d], unit="sample_id", n_boot=NB, seed=SEED)
                paired.append({"rep": rep, "task": task, "direction": dirn, "contrast": f"size_matched_S2m_to_S3|{d}|{v}", **r})
    pd.DataFrame(ladder).to_csv(os.path.join(D, f"shift_ladder_{rep}.csv"), index=False)
    pd.DataFrame(paired).to_csv(os.path.join(D, f"shift_paired_{rep}.csv"), index=False)

    # ---------------- Phase 10 source-validity criterion ----------------
    val = []
    for task in P.task.unique():
        for src, tgt in [("annual_sowthistle", "little_mallow"), ("little_mallow", "annual_sowthistle")]:
            s1 = M[(M.task == task) & (M.protocol == "S1") & (M.direction == SHORT[src]) & (M.scope == "pooled")].iloc[0]
            s5 = M[(M.task == task) & (M.protocol == "S5") & (M.direction == f"{SHORT[src]}->{SHORT[tgt]}") & (M.scope == "pooled")].iloc[0]
            ok_acq = s1.ci_acq_lo > s1.chance
            ok_ses = s1.ci_ses_lo > s1.chance
            val.append({"rep": rep, "task": task, "direction": f"{SHORT[src]}->{SHORT[tgt]}",
                        "source_S1_bacc": s1.bacc, "source_S1_ci_acq": f"[{s1.ci_acq_lo:.3f}, {s1.ci_acq_hi:.3f}]",
                        "source_S1_ci_ses": f"[{s1.ci_ses_lo:.3f}, {s1.ci_ses_hi:.3f}]", "chance": s1.chance,
                        "valid_acq_criterion": bool(ok_acq), "valid_session_criterion": bool(ok_ses),
                        "transfer_S5_bacc": s5.bacc, "transfer_S5_ci_acq": f"[{s5.ci_acq_lo:.3f}, {s5.ci_acq_hi:.3f}]",
                        "interpretation": ("interpretable as species-transfer evidence (source temporally valid)" if ok_acq and ok_ses
                                           else "partially interpretable (valid only under acquisition bootstrap)" if ok_acq
                                           else "NOT interpretable as isolated species generalization (source temporal validity not established)")})
    pd.DataFrame(val).to_csv(os.path.join(D, f"source_validity_{rep}.csv"), index=False)

    # ---------------- exploratory target-selected best ----------------
    E = pd.read_csv(os.path.join(D, f"exploratory_{rep}.csv"), dtype=str).fillna("")
    E["bacc"] = E["bacc"].astype(float)
    E = E[E.protocol.isin(["S2", "S3", "S5"])]
    best = E.loc[E.groupby(["task", "protocol", "split_id"]).bacc.idxmax()]
    best = best.assign(note="TARGET-SELECTED (exploratory; optimistic by construction; never headline)")
    best.to_csv(os.path.join(D, f"exploratory_best_{rep}.csv"), index=False)

    print(M[M.scope.isin(["pooled", "pooled_shared_dates"])][["task", "protocol", "direction", "n", "bacc", "ci_acq_lo", "ci_acq_hi", "ci_ses_lo", "ci_ses_hi", "macro_f1"]].round(3).to_string(index=False))
    print(pd.DataFrame(ladder)[["task", "direction", "level", "n", "bacc", "ci_acq_lo", "ci_acq_hi"]].round(3).to_string(index=False))
    print(pd.DataFrame(paired)[["task", "direction", "contrast", "delta", "lo", "hi"]].round(3).to_string(index=False))
    print(pd.DataFrame(val).to_string(index=False))
