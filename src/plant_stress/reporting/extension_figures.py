"""Figures for the research extensions. Reads saved tables only (no model fitting)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plant_stress.utils.common import TABLES
from plant_stress.utils.plotting import save, use_paper_style

E1 = TABLES / "potato_physiology"
SESS = ["DAI10", "DAI40", "DAI70"]


def fig_e1_potato_physiology() -> str:
    """Three panels: (a) physiological water effect per session, (b) balanced accuracy of the
    water label under leave-one-session-out for physiology vs spectra, (c) within-session AUC."""
    use_paper_style()
    H1 = pd.read_csv(E1 / "h1_label_validity.csv")
    C = pd.read_csv(E1 / "h2_h4_h5_classification_metrics.csv")
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.9))

    traits = [("log_gsw", "log stomatal conductance"), ("Photo", "net photosynthesis"), ("PhiPS2", "PSII efficiency (ΦPSII)")]
    w = 0.26
    for k, (t, lab) in enumerate(traits):
        d = H1[H1.trait == t].sort_values("dai")
        x = np.arange(3) + (k - 1) * w
        bars = ax[0].bar(x, d.hedges_g_WD_minus_WW, w, label=lab, color=["#2b6cb0", "#38a169", "#d69e2e"][k])
        for b, p in zip(bars, d.p_holm):
            if p < 0.05:
                ax[0].text(b.get_x() + b.get_width() / 2, b.get_height() - 0.03, "*", ha="center", va="top", fontsize=9)
    ax[0].axhline(0, color="k", lw=0.6)
    ax[0].set_xticks(range(3), SESS)
    ax[0].set_ylabel("Hedges g, WD − WW")
    ax[0].set_title("(a) Physiological effect of water deficit", loc="left")
    ax[0].set_ylim(-1.75, 0.1)
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1, fontsize=7)
    ax[0].text(0.99, 0.02, "* Holm p < 0.05", transform=ax[0].transAxes, ha="right", fontsize=7)

    def get(analysis, protocol, col):
        q = C[(C.analysis == analysis) & (C.protocol == protocol)].set_index("scope")
        return q.reindex(SESS)[col].to_numpy(), q

    series = [("H2_physiology_only_logreg", "P1", "physiology, plant-grouped", "#2f855a", "o"),
              ("H2_physiology_only_logreg", "P2", "physiology, unseen session", "#68d391", "s"),
              ("H4_spectral_classifier_inductive", "P2", "VNIR spectra, unseen session", "#c53030", "^")]
    for j, (a, p, lab, col, mk) in enumerate(series):
        v, q = get(a, p, "bacc")
        lo, hi = q.reindex(SESS).ci_lo.to_numpy(), q.reindex(SESS).ci_hi.to_numpy()
        x = np.arange(3) + (j - 1) * 0.12
        ax[1].errorbar(x, v, yerr=[v - lo, hi - v], fmt=mk, color=col, label=lab, capsize=2, ms=5)
    ax[1].axhline(0.5, ls="--", color="grey", lw=0.8)
    ax[1].set_xticks(range(3), SESS)
    ax[1].set_ylim(0.25, 0.95)
    ax[1].set_ylabel("balanced accuracy (WD vs WW)")
    ax[1].set_title("(b) Water label: physiology vs spectra", loc="left")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1, fontsize=7)

    for j, (a, lab, col, mk) in enumerate([("H2_physiology_only_logreg", "physiology (P2)", "#68d391", "s"),
                                            ("H4_spectral_classifier_inductive", "spectral classifier (P2)", "#c53030", "^"),
                                            ("H4_predicted_log_gsw_score", "spectra→predicted gsw (P2)", "#805ad5", "D")]):
        q = C[(C.analysis == a) & (C.protocol == "P2")].set_index("scope").reindex(SESS)
        ax[2].plot(np.arange(3) + (j - 1) * 0.1, q.auc_mean_within_session, mk, color=col, label=lab, ms=6)
    ax[2].axhline(0.5, ls="--", color="grey", lw=0.8)
    ax[2].set_xticks(range(3), SESS)
    ax[2].set_ylim(0.1, 0.95)
    ax[2].set_ylabel("ROC AUC within held-out session")
    ax[2].set_title("(c) Ranking within the unseen session", loc="left")
    ax[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1, fontsize=7)
    fig.tight_layout()
    return save(fig, "figE1_potato_physiology", subdir="extension")


def fig_e2_replication() -> str:
    """(a) random / plant-grouped / unseen-session / unseen-plant+session balanced accuracy for the
    Potato-NW experiment (existing tables) and the Potato-CV experiment (E2), VNIR, water deficit;
    (b) per-session unseen-session accuracy and within-session AUC for the Potato-CV experiment."""
    use_paper_style()
    E = pd.read_csv(TABLES / "external_validation.csv")
    E = E[(E.sensor == "vnir") & (E.task == "water_binary")].set_index("protocol")
    M = pd.read_csv(TABLES / "potato2021" / "metrics.csv")
    M = M[(M.variant == "vnir|k4|primary47")]
    pooled = M[M.scope == "pooled"].set_index("protocol")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1.3, 1]})
    pairs = [("random", "P0", "Q0"), ("plant-grouped", "P1", "Q1"), ("unseen session", "P2", "Q2"),
             ("unseen plant\n+ session", "P4", "Q4")]
    x = np.arange(len(pairs))
    for j, (lab, col, off) in enumerate([("Potato-NW (70 plants, 3 sessions)", "#4a5568", -0.18),
                                         ("Potato-CV (47 plants, 5 sessions)", "#dd6b20", 0.18)]):
        v, lo, hi = [], [], []
        for _, p24, p21 in pairs:
            if j == 0:
                ci = [float(t) for t in E.loc[p24, "ci_plant"].strip("[]").split(",")]
                v.append(E.loc[p24, "bacc"]); lo.append(ci[0]); hi.append(ci[1])
            else:
                v.append(pooled.loc[p21, "bacc"]); lo.append(pooled.loc[p21, "ci_plant_lo"]); hi.append(pooled.loc[p21, "ci_plant_hi"])
        v, lo, hi = map(np.asarray, (v, lo, hi))
        ax[0].bar(x + off, v, 0.34, color=col, label=lab, yerr=[v - lo, hi - v], capsize=2, error_kw={"lw": 0.8})
    ax[0].axhline(0.5, ls="--", color="grey", lw=0.8)
    ax[0].set_xticks(x, [p[0] for p in pairs])
    ax[0].set_ylim(0.3, 1.0)
    ax[0].set_ylabel("balanced accuracy, water deficit (VNIR)")
    ax[0].set_title("(a) Same laboratory, two separate experiments", loc="left")
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=7, ncol=1)
    q2 = M[(M.protocol == "Q2") & M.scope.str.match(r"^S\d$")].sort_values("scope")
    xs = np.arange(len(q2))
    ax[1].errorbar(xs - 0.08, q2.bacc, yerr=[q2.bacc - q2.ci_plant_lo, q2.ci_plant_hi - q2.bacc], fmt="o",
                   color="#dd6b20", capsize=2, label="balanced accuracy")
    ax[1].plot(xs + 0.08, q2.auc_within_session, "D", color="#805ad5", label="ROC AUC")
    ax[1].axhline(0.5, ls="--", color="grey", lw=0.8)
    ax[1].set_xticks(xs, [f"session {s[1:]}" for s in q2.scope])
    ax[1].set_ylim(0.1, 1.0)
    ax[1].set_title("(b) Potato-CV: each session held out", loc="left")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=7, ncol=2)
    fig.tight_layout()
    return save(fig, "figE2_potato2021_replication", subdir="extension")
