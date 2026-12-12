"""E6 figure: prospective checklist test on ADA 2025 sugar beet (saved tables only).

Run: PYTHONPATH=src python scripts/13_sugarbeet.py --stage figures
"""
from __future__ import annotations

import pandas as pd

from plant_stress.reporting.consolidation_figures import (
    AQUA,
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

T = TABLES / "sugarbeet"
LADDER = ["N0 random rows", "A plant-grouped", "B leave-one-day-out", "A2-D unseen plant + unseen day",
          "A2-F forward chronological", "C deficit-bed held out"]
CONTROLS = ["spectra (plant pixels)", "B6-ref gray reference only", "B6-bg background only",
            "B6-size canopy size only", "B2-pos within-bed position"]


def fig_e6():
    R = pd.read_csv(T / "results.csv").set_index("analysis")
    dev = pd.read_csv(T / "development_per_day.csv")
    tg = pd.read_csv(T / "b4_turgor_change_by_bed_day.csv")
    fig = plt.figure(figsize=(11, 6.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], width_ratios=[1.05, 1], hspace=0.55, wspace=0.75)
    a = fig.add_subplot(gs[0, 0])
    rows = [(f"Stress: {k}", R.loc[f"stress | {k}"], BLUE) for k in LADDER if f"stress | {k}" in R.index]
    rows.append(("Stress: B1-referenced (minus own pre mean)",
                 R.loc["stress | B1-referenced (minus own pre-treatment mean)"], AQUA))
    for i, (lab, r, col) in enumerate(rows):
        y = len(rows) - 1 - i
        _dotci(a, y, r.bacc, r.lo, r.hi, col)
        a.text(max(r.hi, r.bacc) + 0.015, y, f"{r.bacc:.2f}", va="center", fontsize=7, color=INK2)
    a.set_yticks(range(len(rows)), [r[0] for r in rows][::-1], fontsize=7.5)
    a.axvline(0.5, color=NEUTRAL, ls="--", lw=1)
    a.set_xlim(0.3, 1.05)
    a.set_xlabel("Balanced accuracy, deficit vs control (95 % CI)")
    a.set_title("(a) Stress window 4–14 Sep: boundary ladder", loc="left", fontsize=9)

    b = fig.add_subplot(gs[0, 1])
    rows = []
    for k in CONTROLS:
        for w, col in (("pre", ORANGE), ("stress", BLUE)):
            if f"{w} | {k}" in R.index:
                rows.append((f"{'Pre' if w == 'pre' else 'Stress'}: {k}", R.loc[f"{w} | {k}"], col))
    for i, (lab, r, col) in enumerate(rows):
        y = len(rows) - 1 - i
        _dotci(b, y, r.bacc, r.lo, r.hi, col, size=22)
        b.text(max(r.hi, r.bacc) + 0.015, y, f"{r.bacc:.2f}", va="center", fontsize=6.8, color=INK2)
    b.set_yticks(range(len(rows)), [r[0] for r in rows][::-1], fontsize=7)
    b.axvline(0.5, color=NEUTRAL, ls="--", lw=1)
    b.set_xlim(0.2, 1.05)
    b.set_xlabel("Balanced accuracy (95 % CI), plant-grouped")
    b.set_title("(b) B1 pre-treatment control and nuisance baselines", loc="left", fontsize=9)

    c = fig.add_subplot(gs[1, 0])
    dev = dev.sort_values("date")
    x = pd.to_datetime(dev.date, format="%Y_%m_%d")
    c.fill_between(x, dev.lo, dev.hi, color=BLUE, alpha=0.15, lw=0)
    c.plot(x, dev.bacc, color=BLUE, lw=2, marker="o", ms=3.5)
    c.axhline(0.5, color=NEUTRAL, ls="--", lw=1)
    c.axvline(pd.Timestamp("2025-09-03 11:00"), color=INK2, lw=1)
    c.text(pd.Timestamp("2025-09-03 14:00"), 0.32, "irrigation off\n(W2, W3)", fontsize=6.8, color=INK2)
    c.set_ylim(0.3, 1.02)
    c.set_ylabel("Per-day balanced accuracy")
    c.set_title("(c) B5 per-day classifier (spectra, plant-grouped)", loc="left", fontsize=9)
    c.tick_params(axis="x", labelsize=7, rotation=30)

    d = fig.add_subplot(gs[1, 1], sharex=c)
    for bed, col in (("W1", NEUTRAL), ("W2", ORANGE), ("W3", "#b24a12")):
        g = tg[tg.bed == bed].sort_values("date")
        d.plot(pd.to_datetime(g.date, format="%Y_%m_%d"), g.median_delta, color=col, lw=2, label=bed)
    d.axvline(pd.Timestamp("2025-09-03 11:00"), color=INK2, lw=1)
    d.axhline(0, color=GRID, lw=1)
    d.set_ylabel("Turgor clip, change since 2 Sep\n(raw units; higher = lower turgor)", fontsize=7.5)
    d.set_title("(d) B4 label physiology (descriptive)", loc="left", fontsize=9)
    d.legend(fontsize=7, loc="upper left")
    d.tick_params(axis="x", labelsize=7, rotation=30)
    fig.text(0.01, -0.03,
             "24 plants (8 per bed), drawn by a fixed seed before any image was opened. Bed and treatment are perfectly "
             "confounded (W1 control; W2, W3 deficit), known from the documentation.\nCIs: 2,000 plant-cluster resamples "
             "stratified by bed, conditional on these plants, beds and days. Fixed L2 logistic regression; no model selection.",
             fontsize=6.8, color=INK2, ha="left")
    save(fig, "figE6_sugarbeet_checklist")


def make_figures():
    fig_e6()
