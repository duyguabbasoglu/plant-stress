"""Traceability index: each headline result is re-read from the saved table that produced it
and written to outputs/tables/key_numbers.csv together with its source file and row filter.
"""

from __future__ import annotations

import os

import pandas as pd

from plant_stress.utils.common import ROOT, TABLES

T_REL = "outputs/tables"


def run() -> None:
    rows = []

    def pick(id_, desc, path, where: dict, cols=("bacc",)):
        src = f"{T_REL}/{path}"
        p = os.path.join(TABLES, path)
        if not os.path.exists(p):
            rows.append({"id": id_, "description": desc, "source": src, "filter": str(where), "status": "MISSING"})
            return
        d = pd.read_csv(p, dtype={"target_date": str})
        for k, v in where.items():
            d = d[d[k] == v]
        if len(d) != 1:
            rows.append({"id": id_, "description": desc, "source": src, "filter": str(where), "status": f"matched {len(d)} rows"})
            return
        r = d.iloc[0]
        rec = {"id": id_, "description": desc, "source": src, "filter": str(where), "status": "ok"}
        for i, c in enumerate(cols):
            rec[f"value{i + 1}_name"], rec[f"value{i + 1}"] = c, r[c]
        rows.append(rec)

    CI = ("bacc", "ci_acq_lo", "ci_acq_hi")
    SM = "shift/shift_metrics_mean_spectrum.csv"
    for task in ("five_way", "binary"):
        t = "5way" if task == "five_way" else "bin"
        for sp in ("AS", "LM"):
            for p in ("S0", "S0p", "S1"):
                pick(f"{p.lower()}_{sp.lower()}_{t}", f"mean spectrum {p} {sp} {task} pooled", SM,
                     {"task": task, "protocol": p, "direction": sp, "scope": "pooled"}, CI + ("ci_ses_lo", "ci_ses_hi", "macro_f1"))
        for d in ("AS->LM", "LM->AS"):
            dd = d.replace("->", "2").lower()
            pick(f"s5_{dd}_{t}", f"mean spectrum S5 {d} {task}", SM, {"task": task, "protocol": "S5", "direction": d, "scope": "pooled"}, CI + ("macro_f1",))
            for p in ("S2", "S3"):
                pick(f"{p.lower()}_{dd}_{t}", f"mean spectrum {p} {d} {task} pooled shared dates", SM,
                     {"task": task, "protocol": p, "direction": d, "scope": "pooled_shared_dates"}, CI)
                for date in ("2025-01-24", "2025-02-05"):
                    pick(f"{p.lower()}_{dd}_{t}_{date[5:]}", f"mean spectrum {p} {d} {task} date {date}", SM,
                         {"task": task, "protocol": p, "direction": d, "scope": f"date={date}"}, CI)
            for c in ("species_shift_S1_to_S2", "date_removal_S2_to_S3", "temporal_S0_to_S1"):
                pick(f"pair_{c}_{dd}_{t}", f"paired {c} {d} {task}", "shift/shift_paired_mean_spectrum.csv",
                     {"task": task, "direction": d, "contrast": c}, ("delta", "lo", "hi"))
            for lvl in ("L0_same_species_random(S0)", "L1_same_species_unseen_session(S1)"):
                pick(f"ladder_{lvl[:2]}_{dd}_{t}", f"ladder {lvl} target of {d} {task}", "shift/shift_ladder_mean_spectrum.csv",
                     {"task": task, "direction": d, "level": lvl}, CI)
            pick(f"ladder_L2m_{dd}_{t}", f"size-matched S2m mean {d} {task}", "shift/shift_ladder_mean_spectrum.csv",
                 {"task": task, "direction": d, "level": "L2m_cross_species_shared_date_size_matched(S2m, mean over drop choices)"}, ("bacc",))
    SV = "source_validity.csv"
    for sp in ("AS", "LM"):
        for task in ("five_way", "binary"):
            pick(f"perm_mean_{sp.lower()}_{task}", f"permutation validity mean spectrum {sp} {task}", SV,
                 {"rep": "mean_spectrum", "species": sp, "task": task}, ("S1_nested_bacc", "p_perm", "p_holm_within_rep", "null_mean", "verdict"))
    for rep in ("dist_all", "pixsnv_all", "spatial", "dist_all+spatial", "morph", "probe_wbi"):
        for sp in ("AS", "LM"):
            for task in ("five_way", "binary"):
                pick(f"perm_{rep}_{sp.lower()}_{task}", f"permutation validity {rep} {sp} {task}", SV,
                     {"rep": rep, "species": sp, "task": task}, ("S1_nested_bacc", "p_perm", "p_holm_within_rep", "verdict"))
    DM = "deep/learned_models_summary.csv"
    for m in ("cnn", "mil"):
        pick(f"deep_{m}_S1_AS_binary", f"{m} S1 AS binary", DM,
             {"model": m, "task": "binary", "protocol": "S1", "direction": "AS"}, ("bacc_mean", "bacc_sd", "n_seeds_delta_ci_below0"))
    LS = "sensitivity_results.csv"
    LSx = pd.read_csv(os.path.join(TABLES, LS))
    LSx = LSx[LSx.protocol.isin(["S1", "S5"])]
    rows.append({"id": "labelsens_max_abs_delta_excluding_mean_as_binary", "description": "max |delta| S1/S5 all reps except mean_spectrum AS binary S1",
                 "source": f"{T_REL}/{LS}", "status": "ok", "value1_name": "max_abs_delta",
                 "value1": LSx[~((LSx.rep == "mean_spectrum") & (LSx.task == "binary") & (LSx.protocol == "S1") & (LSx.direction == "AS"))].delta.abs().max()})

    RP = "representations/representation_paired_vs_mean.csv"
    for rep in ("pixsnv_mean", "pixsnv_all", "spatial", "dist_all", "dist_all+spatial", "morph", "texture", "probe_wbi"):
        for proto, d in (("S1", "AS"), ("S1", "LM"), ("S5", "AS->LM"), ("S5", "LM->AS")):
            pick(f"rep_{rep}_{proto}_{d.replace('->', '2')}_5way", f"{rep} vs mean spectrum {proto} {d} 5-way", RP,
                 {"rep": rep, "task": "five_way", "protocol": proto, "direction": d}, ("bacc_rep", "delta_vs_mean", "delta_lo", "delta_hi"))
    P = pd.read_csv(os.path.join(TABLES, RP))
    rows.append({"id": "rep_paired_counts", "description": "paired rep-vs-mean comparisons: total / CI>0 / CI<0", "source": f"{T_REL}/{RP}",
                 "status": "ok", "value1_name": "n_total", "value1": len(P), "value2_name": "n_better", "value2": int((P.delta_lo > 0).sum()),
                 "value3_name": "n_worse", "value3": int((P.delta_hi < 0).sum())})
    for rep in ("mean_spectrum", "dist_mean", "texture", "morph", "spatial", "dist_all+spatial", "mean+index_dist+spatial", "probe_wbi"):
        pick(f"species_id_{rep}", f"species identity bacc (leave-one-shared-date-out) {rep}", "representations/species_identity_diagnostic.csv",
             {"rep": rep}, ("species_bacc_leave_one_shared_date_out",))

    for m in ("cnn", "mil"):
        for proto, d in (("S1", "AS"), ("S1", "LM"), ("S3", "AS->LM"), ("S3", "LM->AS"), ("S5", "AS->LM"), ("S5", "LM->AS")):
            pick(f"deep_{m}_{proto}_{d.replace('->', '2')}_5way", f"{m} {proto} {d} 5-way (seed mean, SD)", DM,
                 {"model": m, "task": "five_way", "protocol": proto, "direction": d},
                 ("bacc_mean", "bacc_sd", "n_seeds", "n_seeds_delta_ci_above0", "n_seeds_delta_ci_below0"))

    for sensor in ("vnir", "vnir+swir"):
        for task in ("water_binary", "treatment10"):
            for p in ("P0", "P0w", "P1", "P2", "P3", "P4", "P4f"):
                pick(f"potato_{sensor}_{task}_{p}", f"potato {sensor} {task} {p}", "potato/potato_metrics.csv",
                     {"sensor": sensor, "task": task, "protocol": p, "scope": "pooled"}, ("bacc", "ci_plant_lo", "ci_plant_hi"))
            for c in ("P0 - P1", "P1 - P2", "P0 - P2", "P2 - P4"):
                pick(f"potato_{sensor}_{task}_{c.replace(' ', '')}", f"potato paired {c}", "potato/potato_paired.csv",
                     {"sensor": sensor, "task": task, "contrast": c}, ("delta", "lo", "hi"))

    pr = pd.read_csv(os.path.join(TABLES, "probe/probe_stability.csv"))
    for sp in ("AS", "LM"):
        r = pr[(pr.feature == "WBI_meanspec") & (pr.contrast == "drought-standard") & (pr.scope == f"within {sp} across sessions")].iloc[0]
        rows.append({"id": f"probe_wbi_drought_{sp.lower()}", "description": "WBI drought-standard Hedges g across sessions: mean, SD, sign consistency",
                     "source": f"{T_REL}/probe/probe_stability.csv", "status": "ok", "value1_name": "mean_g", "value1": r.mean_g,
                     "value2_name": "sd_g", "value2": r.sd_g, "value3_name": "sign_consistency", "value3": r.sign_consistency})

    for rep in ("mean_spectrum",):
        for task in ("five_way", "binary"):
            for proto, d in (("S1", "AS"), ("S1", "LM"), ("S5", "AS->LM"), ("S5", "LM->AS")):
                pick(f"labelsens_{rep}_{task}_{proto}_{d.replace('->', '2')}", f"label sensitivity {rep} {task} {proto} {d}", LS,
                     {"rep": rep, "task": task, "protocol": proto, "direction": d}, ("bacc_full", "bacc_excl", "delta"))

    # ---- added analyses (final cleanup) ----
    VP = "spectral_variance_partition.csv"
    for ds, scope, terms in (("weeds", "annual_sowthistle", ("session", "treatment", "session x treatment", "residual")),
                             ("weeds", "little_mallow", ("session", "treatment", "session x treatment", "residual")),
                             ("weeds", "shared_dates_both_species", ("species", "date", "treatment", "residual")),
                             ("potato", "all_plants", ("session", "water", "nematode", "plant within treatment", "session x treatment",
                                                       "session x water", "residual"))):
        for term in terms:
            for inp in ("snv_bandz", "snv"):
                pick(f"var_{ds}_{scope}_{term.replace(' ', '_')}_{inp}", f"variance partition {ds} {scope} {term} ({inp})", VP,
                     {"dataset": ds, "scope": scope, "input": inp, "term": term}, ("ss_fraction", "pseudo_F", "p_perm", "df"))
    ER = "per_session_errors.csv"
    E = pd.read_csv(os.path.join(TABLES, ER), dtype={"test_session": str})
    for ds, task, proto, dirn in (("weeds", "five_way", "S1", "AS"), ("weeds", "five_way", "S1", "LM"), ("weeds", "binary", "S1", "AS"),
                                  ("weeds", "binary", "S1", "LM"), ("weeds", "five_way", "S5", "AS->LM"), ("weeds", "five_way", "S5", "LM->AS"),
                                  ("potato", "water_binary", "P1", "potato"), ("potato", "water_binary", "P2", "potato"),
                                  ("potato", "water_binary", "P4", "potato")):
        q = E[(E.dataset == ds) & (E.task == task) & (E.protocol == proto) & (E.direction == dirn) & (E.test_session != "pooled")]
        rows.append({"id": f"sess_{ds}_{task}_{proto}_{dirn.replace('->', '2')}", "description": f"per-session bacc range {ds} {task} {proto} {dirn}",
                     "source": f"{T_REL}/{ER}", "status": "ok" if len(q) else "MISSING",
                     "value1_name": "min_session_bacc", "value1": q.bacc.min(), "value2_name": "max_session_bacc", "value2": q.bacc.max(),
                     "value3_name": "n_sessions", "value3": len(q), "value4_name": "n_sessions_ci_above_chance", "value4": int(q.ci_above_chance.sum()),
                     "value5_name": "max_dominant_pred_share", "value5": q.dominant_pred_share.max()})
        for _, r in q.iterrows():
            pick(f"sess_{ds}_{task}_{proto}_{dirn.replace('->', '2')}_{r.test_session}", f"per-session {ds} {task} {proto} {dirn} {r.test_session}", ER,
                 {"dataset": ds, "task": task, "protocol": proto, "direction": dirn, "test_session": r.test_session},
                 ("bacc", "ci_lo", "ci_hi", "dominant_pred_class", "dominant_pred_share"))
    NIR = "eda/nir_treatment_differences.csv"
    for sp in ("AS", "LM"):
        for tr in ("drought", "overwater", "highfert", "lowfert"):
            pick(f"nir_{sp.lower()}_{tr}", f"NIR (760-1000 nm) treatment-minus-control reflectance, pooled, {sp} {tr}", NIR,
                 {"species": sp, "scope": "pooled", "treatment": tr},
                 ("delta_nir_reflectance_vs_control", "same_sign_both_species_pooled", "session_sign_consistency"))

    K = pd.DataFrame(rows)
    K.to_csv(os.path.join(TABLES, "key_numbers.csv"), index=False)
    bad = K[K.status != "ok"]
    print(f"{len(K)} key numbers; {len(bad)} not ok")
    if len(bad):
        print(bad[["id", "status", "source"]].to_string(index=False))
    assert ROOT  # paths are relative to the repository root
