"""E5 figure: modality x protocol interaction, Potato-NW vs maize (read from saved tables only).

Run: PYTHONPATH=src python scripts/14_maize_physiology.py --stage figures
"""
from __future__ import annotations

import pandas as pd

from plant_stress.reporting.consolidation_figures import (
    BLUE,
    GRID,
    INK2,
    NEUTRAL,
    ORANGE,
    _dotci,
    plt,
    save,
)
from plant_stress.utils.common import TABLES

M = TABLES / "maize_physiology"
PP = TABLES / "potato_physiology"


def fig_e5():
    met = pd.read_csv(M / "metrics_TF.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 3.9), gridspec_kw={"width_ratios": [1, 1.25]})
    a = ax[0]
    protos = ["T1 pot-grouped", "T2 unseen time block"]
    style = {"physiology": (ORANGE, "-", "Physiology (3 traits)"),
             "spectra": (BLUE, "-", "Spectra (pot-date mean)"),
             "spectra PCA-3": (NEUTRAL, "--", "Spectra, PCA-3"),
             "S-near spectra (nearest image)": ("#7aa9e8", ":", "Spectra, nearest image")}
    for f, (col, ls, lab) in style.items():
        r = met[met.features == f].set_index("protocol").loc[protos]
        x = [0, 1]
        a.plot(x, r.bacc, color=col, ls=ls, lw=2, marker="o", ms=5, label=lab, zorder=3)
        for xi, (_, row) in zip(x, r.iterrows()):
            a.plot([xi, xi], [row.bacc_lo, row.bacc_hi], color=col, lw=1, alpha=0.55)
    a.axhline(0.5, color=NEUTRAL, ls="--", lw=1)
    a.set_xticks([0, 1], ["Pot-grouped (T1)", "Unseen time block (T2)"])
    a.set_xlim(-0.3, 1.3)
    a.set_ylim(0.3, 0.9)
    a.set_ylabel("Balanced accuracy (95 % CI)")
    a.set_title("(a) Maize TF-B104: 74 pot-dates, 24 pots", loc="left", fontsize=9)
    a.legend(fontsize=7, loc="upper right")

    b = ax[1]
    pn = pd.read_csv(PP / "posthoc_interaction_modality_by_protocol.csv").iloc[0]
    tf = pd.read_csv(M / "interaction_TF.csv").set_index("estimand")
    dr = pd.read_csv(M / "interaction_DR.csv").set_index("estimand")
    key = "I: (phys - spec)[holdout] - (phys - spec)[pot-grouped]"
    rows = [
        ("Potato-NW, sessions (post-hoc; 70 plants)", pn.estimate, pn.lo, pn.hi, ORANGE),
        ("Maize TF, time blocks: PRIMARY (24 pots)", tf.loc[key, "estimate"], tf.loc[key, "lo"], tf.loc[key, "hi"], BLUE),
        ("  TF, spectra PCA-3 (dimension control)", *tf.loc["I with spectra PCA-3 (dimension control)",
                                                          ["estimate", "lo", "hi"]], NEUTRAL),
        ("  TF, nearest-image spectra (A-1)", *tf.loc["I with S-near spectra (Amendment A-1 sensitivity)",
                                                   ["estimate", "lo", "hi"]], NEUTRAL),
        ("Maize DR, dates: secondary (26 pots)", dr.loc[key, "estimate"], dr.loc[key, "lo"], dr.loc[key, "hi"], NEUTRAL),
    ]
    for i, (lab, v, lo, hi, col) in enumerate(rows):
        y = len(rows) - 1 - i
        _dotci(b, y, v, lo, hi, col)
        b.text(max(hi, v) + 0.02, y, f"{v:+.3f} ({lo:+.2f} to {hi:+.2f})", va="center", fontsize=7, color=INK2)
    b.set_yticks(range(len(rows)), [r[0] for r in rows][::-1], fontsize=7.5)
    b.axvline(0, color=NEUTRAL, ls="--", lw=1)
    b.axvspan(pn.lo, pn.hi, color=ORANGE, alpha=0.08, lw=0)
    b.set_xlim(-0.35, 0.75)
    b.set_xlabel("Interaction: (phys − spec)[held out] − (phys − spec)[grouped]")
    b.set_title("(b) Interaction estimates, unit-cluster bootstrap 95 % CI", loc="left", fontsize=9)
    b.grid(axis="y", color=GRID)
    fig.text(0.01, -0.06,
             "Same rows in all arms; fixed L2 logistic regression, no model selection; PCA fitted inside training folds. "
             "Shaded band: Potato-NW interval. Intervals are conditional on the observed\nsessions, blocks or dates and the "
             "saved out-of-fold predictions. Maize spectra were analysed before (E4); the physiology was not. "
             "Pre-specified decision for the primary: CI includes 0 → inconclusive.",
             fontsize=6.8, color=INK2, ha="left")
    fig.tight_layout()
    save(fig, "figE5_maize_interaction")


def make_figures():
    fig_e5()
