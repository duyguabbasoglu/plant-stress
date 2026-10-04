"""Pre-registered 970 nm water-band probe (docs/preregistration/water_probe.md).

Primary:     WBI = R(899.06) / R(969.63)
Sensitivity: NDWI970 = (R(859.42) - R(969.63)) / (R(859.42) + R(969.63))
Both on the published ROI mean spectrum; ROI-median versions come from the cube
features (data/processed/features/probe_wbi_ndwi.npz) when available.

Outputs (outputs/tables/probe/):
  probe_values.csv        per acquisition
  probe_trajectories.csv  mean, SE by species x treatment x session
  probe_effects.csv       per species x session: Hedges g (each stress vs standard,
                          acquisition-bootstrap CI) and one-way eta^2 of treatment
  probe_stability.csv     sign consistency of drought-vs-standard g across sessions
                          and across species on the two shared dates
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import SHARED_DATES, SHORT
from plant_stress.utils.common import FEATURES, SEED, TABLES_PROBE

OUT = TABLES_PROBE


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    J = 1 - 3 / (4 * (na + nb) - 9)
    return float(J * (a.mean() - b.mean()) / max(sp, 1e-12))


def eta2(v: np.ndarray, g: np.ndarray) -> float:
    grand = v.mean()
    ssb = sum(len(v[g == k]) * (v[g == k].mean() - grand) ** 2 for k in np.unique(g))
    return float(ssb / max(((v - grand) ** 2).sum(), 1e-12))


def run() -> None:
    os.makedirs(OUT, exist_ok=True)
    md, X, wl = load_dataset()
    b = lambda nm: int(np.argmin(np.abs(wl - nm)))  # noqa: E731
    assert abs(wl[b(900)] - 899.06) < 0.01 and abs(wl[b(970)] - 969.63) < 0.01 and abs(wl[b(860)] - 859.42) < 0.01, \
        "band positions differ from the pre-registration"
    V = md[["sample_id", "species", "treatment", "session_date", "stress_binary"]].copy()
    V["WBI_meanspec"] = X[:, b(900)] / X[:, b(970)]
    V["NDWI970_meanspec"] = (X[:, b(860)] - X[:, b(970)]) / (X[:, b(860)] + X[:, b(970)])
    fp = os.path.join(FEATURES, "probe_wbi_ndwi.npz")
    feats = ["WBI_meanspec", "NDWI970_meanspec"]
    if os.path.exists(fp):
        z = np.load(fp, allow_pickle=True)
        if len(z["sample_id"]) == 240:
            F = pd.DataFrame(z["X"], columns=z["feature_names"]).assign(sample_id=z["sample_id"])
            chk = V.merge(F[["sample_id", "WBI_meanspec"]], on="sample_id", suffixes=("", "_cube"))
            assert np.allclose(chk.WBI_meanspec, chk.WBI_meanspec_cube), "cube probe disagrees with mean-spectrum probe"
            V = V.merge(F[["sample_id", "WBI_roi_median", "NDWI970_roi_median"]], on="sample_id")
            feats += ["WBI_roi_median", "NDWI970_roi_median"]
    V.to_csv(os.path.join(OUT, "probe_values.csv"), index=False)

    traj = (V.melt(id_vars=["species", "treatment", "session_date"], value_vars=feats, var_name="feature")
            .groupby(["feature", "species", "treatment", "session_date"]).value.agg(["mean", "std", "count"]).reset_index())
    traj["se"] = traj["std"] / np.sqrt(traj["count"])
    traj.to_csv(os.path.join(OUT, "probe_trajectories.csv"), index=False)

    rng = np.random.default_rng(SEED)
    eff = []
    for f in feats:
        for (sp, d), G in V.groupby(["species", "session_date"]):
            ctrl = G.loc[G.treatment == "standard", f].to_numpy()
            for t in ["drought", "overwater", "highfert", "lowfert"]:
                s = G.loc[G.treatment == t, f].to_numpy()
                boots = [hedges_g(rng.choice(s, len(s)), rng.choice(ctrl, len(ctrl))) for _ in range(2000)]
                eff.append({"feature": f, "species": SHORT[sp], "session_date": d, "contrast": f"{t}-standard",
                            "hedges_g": hedges_g(s, ctrl), "g_lo": np.percentile(boots, 2.5), "g_hi": np.percentile(boots, 97.5),
                            "eta2_treatment": eta2(G[f].to_numpy(), G.treatment.to_numpy())})
    E = pd.DataFrame(eff)
    E.to_csv(os.path.join(OUT, "probe_effects.csv"), index=False)

    stab = []
    for f in feats:
        for c in E.contrast.unique():
            for sp in ["AS", "LM"]:
                g = E[(E.feature == f) & (E.contrast == c) & (E.species == sp)].hedges_g.to_numpy()
                stab.append({"feature": f, "contrast": c, "scope": f"within {sp} across sessions", "n_sessions": len(g),
                             "mean_g": g.mean(), "sd_g": g.std(ddof=1), "sign_consistency": max((g > 0).mean(), (g < 0).mean()),
                             "n_ci_excluding_0": int(((E[(E.feature == f) & (E.contrast == c) & (E.species == sp)].g_lo > 0) |
                                                     (E[(E.feature == f) & (E.contrast == c) & (E.species == sp)].g_hi < 0)).sum())})
            for d in SHARED_DATES:
                sub = E[(E.feature == f) & (E.contrast == c) & (E.session_date == d)].set_index("species").hedges_g
                stab.append({"feature": f, "contrast": c, "scope": f"AS vs LM on {d}", "g_AS": sub.get("AS"), "g_LM": sub.get("LM"),
                             "same_sign": bool(np.sign(sub.get("AS")) == np.sign(sub.get("LM")))})
    S = pd.DataFrame(stab)
    S.to_csv(os.path.join(OUT, "probe_stability.csv"), index=False)
    pd.set_option("display.width", 220)
    print(E[E.feature == "WBI_meanspec"].round(3).to_string(index=False))
    print(S[S.feature == "WBI_meanspec"].round(3).to_string(index=False))
