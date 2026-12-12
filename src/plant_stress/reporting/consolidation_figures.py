"""Consolidation figures C1-C6 and the concise results table.

All numbers are read from saved tables (no model is refitted here):
  outputs/tables/consolidation/*.csv, outputs/tables/calibration/*.csv
Tasks with different label sets are never pooled: each panel carries its own chance line.
Run: PYTHONPATH=src python scripts/11_consolidation.py --stage figures
"""
from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from plant_stress.utils.common import FIGURES, TABLES  # noqa: E402

OUTDIR = FIGURES / "consolidation"
C = TABLES / "consolidation"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, NEUTRAL = "#191919", "#666666", "#e6e6e6", "#9a9a9a"

plt.rcParams.update({
    "font.size": 8.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "savefig.dpi": 300, "pdf.fonttype": 42,
})


def save(fig, name):
    os.makedirs(OUTDIR, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUTDIR / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("figure", name)


def _dotci(ax, y, v, lo, hi, color, size=28):
    ax.plot([lo, hi], [y, y], color=color, lw=2, solid_capstyle="round", zorder=2)
    ax.scatter([v], [y], s=size, color=color, edgecolor="white", linewidth=1.2, zorder=3)


def _held_out(lab):
    return any(k in lab for k in ("held out", "→", "+"))


# ------------------------------------------------------------------------------------------
def _sugarbeet_ladder():
    """E6 stress-window ladder (prospective) plus the post-review reference-aware boundaries."""
    f = TABLES / "sugarbeet" / "results.csv"
    if not f.exists():
        return None
    R = pd.read_csv(f).set_index("analysis")
    rows = []
    for lab, a in (("Random rows", "stress | N0 random rows"), ("Plant-grouped", "stress | A plant-grouped"),
                   ("Day held out", "stress | B leave-one-day-out"),
                   ("Plant + day", "stress | A2-D unseen plant + unseen day"),
                   ("Deficit bed held out", "stress | C deficit-bed held out")):
        r = R.loc[a]
        rows.append((lab, (r.bacc, r.lo, r.hi, False)))
    g = TABLES / "sugarbeet" / "refaware_results.csv"
    if g.exists():
        A = pd.read_csv(g)
        for lab, b in (("Bed row grouped*", "RG bed-row grouped"), ("Row + day*", "RD unseen row + unseen day")):
            r = A[(A.window == "stress") & (A.features == "S plant spectra") & (A.boundary == b)].iloc[0]
            rows.insert(2 if b.startswith("RG") else 5, (lab, (r.bacc, r.row_lo, r.row_hi, True)))
    return rows


def fig_c1_protocols():
    """C1: boundary ladder per dataset, balanced accuracy with unit-cluster 95 % CI."""
    H = pd.read_csv(C / "headline_recompute.csv").set_index("id")
    panels = [
        ("Weeds, sowthistle (5 classes)", 0.2, [("Random", "weeds_AS_S0_5way"), ("Session held out", "weeds_AS_S1_5way")]),
        ("Weeds, mallow (5 classes)", 0.2, [("Random", "weeds_LM_S0_5way"), ("Session held out", "weeds_LM_S1_5way")]),
        ("Potato-NW, VNIR spectra", 0.5, [("Random", "potato2024_P0"), ("Plant-grouped", "potato2024_P1"),
                                          ("Session held out", "potato2024_P2")]),
        ("Potato-CV, VNIR spectra", 0.5, [("Random", "potato2021_Q0"), ("Plant-grouped", "potato2021_Q1"),
                                          ("Session held out", "potato2021_Q2"), ("Plant + session", "potato2021_Q4"),
                                          ("Cultivar held out", "potato2021_C1")]),
        ("Maize (independent lab), VNIR", 0.5, [("Pot-grouped", "maize_MP"), ("Week held out", "maize_MW"),
                                                ("Pot + week", "maize_MWP"), ("Genotype held out", "maize_MG"),
                                                ("Experiment TF→DR", "maize_MX")]),
        ("Lettuce (independent lab), VNIR", 0.5, [("Random 5-fold", "lettuce_spec_LR"), ("Growout held out", "lettuce_spec_LE")]),
    ]
    sb = _sugarbeet_ladder()
    if sb is not None:
        panels.append(("Sugar beet (prospective, E6), stress window", 0.5, sb))
    fig, axes = plt.subplots(2, 4 if sb is not None else 3, figsize=(13.5 if sb is not None else 10, 5.4))
    for ax in axes.ravel()[len(panels):]:
        ax.set_axis_off()
    for ax, (title, chance, rows) in zip(axes.ravel(), panels):
        for i, (lab, hid) in enumerate(rows[::-1]):
            if isinstance(hid, tuple):          # sugar beet: (bacc, lo, hi, post_review)
                v, lo, hi, post = hid
                col = AQUA if post else (ORANGE if _held_out(lab) else BLUE)
            else:
                r = H.loc[hid]
                v, lo, hi = r.bacc_recomputed, r.ci_lo, r.ci_hi
                col = ORANGE if _held_out(lab) else BLUE
            _dotci(ax, i, v, lo, hi, col)
            ax.text(hi + 0.015, i, f"{v:.2f}", va="center", fontsize=7.5, color=INK2)
        ax.set_yticks(range(len(rows)), [lab for lab, _ in rows[::-1]])
        ax.axvline(chance, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
        ax.set_xlim(min(chance - 0.05, 0.15), 1.0)
        ax.set_title(title, loc="left", fontsize=9)
        ax.grid(axis="y", visible=False)
    for ax in axes[1]:
        if ax.axison:
            ax.set_xlabel("Balanced accuracy (95 % CI, unit-cluster bootstrap)")
    fig.tight_layout()
    fig.text(0.01, -0.03, "Dashed line: chance for that task. Blue: within-domain splits; orange: a domain held out. "
             "Weeds CIs are row-level (no plant IDs). Tasks are not pooled across panels.\n"
             "Sugar beet: plant-cluster CIs; green = post-review reference-aware boundaries (not part of the prospective plan), "
             "row-cluster CIs. Treatment = bed (one control bed).", fontsize=7.5, color=INK2)
    save(fig, "figC1_protocol_ladder")


def fig_c2_negative_controls():
    """C2: negative controls and design baselines; verified finding vs unresolved anomaly."""
    L = pd.read_csv(C / "lettuce_design_checks.csv")
    H = pd.read_csv(C / "headline_recompute.csv").set_index("id")
    M = pd.read_csv(C / "maize_day0_audit.csv")
    sb_path = TABLES / "sugarbeet" / "results.csv"
    has_sb = sb_path.exists()
    if has_sb:
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(15.5, 3.6), gridspec_kw={"wspace": 0.9})
    else:
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.4))

    def g(chk, st):
        return L[(L.check.str.startswith(chk)) & (L.set == st)].iloc[0]

    h0, h1 = H.loc["lettuce_DAT0_LR"], H.loc["lettuce_DAT0_LE"]
    MV = pd.read_csv(C / "lettuce_metadata_vs_spectra.csv")
    mv = MV[(MV.set == "DAT0") & (MV.boundary.str.startswith("growout")) & (MV.features.str.startswith("metadata"))].iloc[0]
    rows = [("DAT 0 (onset) spectra, random 5-fold", h0.bacc_recomputed, h0.ci_lo, h0.ci_hi, BLUE),
            ("DAT 0 (onset) spectra, growout held out", h1.bacc_recomputed, h1.ci_lo, h1.ci_hi, BLUE),
            ("DAT 0 metadata only, random 5-fold", g("metadata-only", "DAT0").value, None, None, ORANGE),
            ("DAT 0 metadata only, growout held out", mv.bacc_fixed_lr, None, None, ORANGE),
            ("DAT 5+14 spectra, fixed LR", g("spectra, fixed", "DAT5+14").value, None, None, BLUE),
            ("DAT 5+14 record metadata only", g("metadata-only", "DAT5+14").value, None, None, ORANGE)]
    for i, (lab, v, lo, hi, col) in enumerate(rows[::-1]):
        if lo is None:
            a.scatter([v], [i], s=34, color=col, marker="D", edgecolor="white", zorder=3)
        else:
            _dotci(a, i, v, lo, hi, col)
        a.text((v if hi is None else hi) + 0.02, i, f"{v:.2f}", va="center", fontsize=7.5, color=INK2)
    pu = L[L.check.str.contains("unrestricted")].iloc[0].null_p
    pr = L[L.check.str.contains("within experiment")].iloc[0].null_p
    a.axvline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    a.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    a.set_xlim(0.4, 1.0)
    a.set_xlabel("Balanced accuracy, treatment")
    a.set_title("(a) Lettuce: treatment and record structure not separable", loc="left", fontsize=9)
    a.grid(axis="y", visible=False)

    m0 = H.loc["maize_M0"]
    rows = [("Nested selection (E4 M-0)", m0.bacc_recomputed, m0.ci_lo, m0.ci_hi, None)]
    for st, lab in (("all day-0 rows", "Fixed LR, all 111 rows"), ("one row per pot (first day-0 date)", "Fixed LR, one row per pot")):
        r = M[(M.set == st) & (M.null == "within genotype x first day-0 date")].iloc[0]
        rows.append((lab, r.bacc_fixed_lr, None, None, (r["null_2.5"], r["null_97.5"], r.p_lower)))
    for i, (lab, v, lo, hi, nb) in enumerate(rows[::-1]):
        if nb is not None:
            b.add_patch(plt.Rectangle((nb[0], i - 0.22), nb[1] - nb[0], 0.44, color=GRID, zorder=1))
            b.scatter([v], [i], s=34, color=ORANGE, marker="D", edgecolor="white", zorder=3)
            b.text(nb[1] + 0.015, i, f"{v:.2f}  (p = {nb[2]:.2f})", va="center", fontsize=7.5, color=INK2)
        else:
            _dotci(b, i, v, lo, hi, ORANGE)
            b.text(hi + 0.015, i, f"{v:.2f}", va="center", fontsize=7.5, color=INK2)
    b.axvline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    b.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    b.set_xlim(0.2, 0.85)
    b.set_xlabel("Balanced accuracy at day 0 (V5; not verified pre-treatment)")
    b.set_title("(b) Maize day 0: unresolved, fragile anomaly", loc="left", fontsize=9)
    b.grid(axis="y", visible=False)
    if has_sb:
        R = pd.read_csv(sb_path).set_index("analysis")
        ra = TABLES / "sugarbeet" / "refaware_results.csv"
        A = pd.read_csv(ra) if ra.exists() else None
        pos = R.loc["pre | B2-pos within-bed position"]
        rows = [("Plant spectra", "S plant spectra"),
                ("Uncorrected, corrected mask*", "U1 uncorrected values, corrected-image mask"),
                ("Uncorrected, ref.-free mask*", "U2 uncorrected values, reference-independent mask"),
                ("Gray reference only", "R gray reference only"), ("Background only", "G background only"),
                ("Canopy size only", "Z canopy size only")]
        for i, (lab, feat) in enumerate(rows[::-1]):
            for k, (bnd, col, dy) in enumerate((("P plant-grouped (original)", BLUE, 0.17), ("RG bed-row grouped", AQUA, -0.17))):
                if A is None:
                    continue
                r = A[(A.window == "pre") & (A.features == feat) & (A.boundary == bnd)].iloc[0]
                lo, hi = (r.plant_lo, r.plant_hi) if k == 0 else (r.row_lo, r.row_hi)
                _dotci(c, i + dy, r.bacc, lo, hi, col, size=20)
                c.text(hi + 0.015, i + dy, f"{r.bacc:.2f}", va="center", fontsize=6.8, color=INK2)
        n = len(rows)
        _dotci(c, n, pos.bacc, pos.lo, pos.hi, BLUE, size=20)
        c.text(pos.hi + 0.015, n, f"{pos.bacc:.2f}", va="center", fontsize=6.8, color=INK2)
        labels = [r[0] for r in rows[::-1]] + ["Within-bed position only"]
        c.axvline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
        c.set_yticks(range(n + 1), labels)
        c.set_xlim(0.2, 1.0)
        c.set_xlabel("Balanced accuracy, future treatment group")
        c.set_title("(c) Sugar beet: verified pre-treatment window", loc="left", fontsize=9)
        c.scatter([], [], color=BLUE, s=20, label="plant-grouped (plant-cluster CI)")
        c.scatter([], [], color=AQUA, s=20, label="bed-row grouped (row-cluster CI)")
        c.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.17), ncol=2, fontsize=6.8, handletextpad=0.2, columnspacing=1.0)
        c.grid(axis="y", visible=False)
    else:
        fig.tight_layout()
    fig.text(0.01, -0.3 if has_sb else -0.08, f"(a) DAT 0 = treatment onset, not verified pre-treatment. Permutation p: unrestricted {pu:.3f}; within experiment × "
             f"bank set {pr:.2f} (near-degenerate: 11 % of rows in mixed strata).\n"
             "Diamonds: fixed LR (no CI); dots: canonical nested results with plant-cluster CI.\n"
             "(b) Grey band: central 95 % of a null with pots permuted within genotype × first day-0 date (300 permutations).\n"
             "(c) ADA 2025, 25 Aug – 2 Sep (before irrigation stopped), 24 plants; bed = treatment (known; one control bed). "
             "Bed-row grouping keeps every plant and every shared gray reference on one side of each split\n"
             "(post-review sensitivity analysis, not part of the prospective plan). * Exploratory: reference division removed; "
             "the second also uses a mask computed without the reference.",
             fontsize=7, color=INK2)
    save(fig, "figC2_negative_controls")


def fig_c3_representation():
    """C3: physiology vs spectra (Potato-NW) and omics vs spectra (lettuce), same units."""
    E = pd.read_csv(C / "e1_dimension_matched.csv")
    H = pd.read_csv(C / "headline_recompute.csv").set_index("id")
    e5 = TABLES / "maize_physiology" / "interaction_TF.csv"
    if e5.exists():
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(16.5, 3.6), gridspec_kw={"width_ratios": [1.2, 1, 0.9], "wspace": 1.05})
    else:
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1.2, 1]})
    style = {"physiology (3 traits)": (ORANGE, "Physiology (3 traits)"), "spectra (160 bands)": (BLUE, "Spectra (160 bands)"),
             "spectra PCA-3 (train-fold)": (NEUTRAL, "Spectra, PCA-3"),
             "spectra top-3 F bands (train-fold)": ("#bdbdbd", "Spectra, top-3 bands")}
    for feat, (col, lab) in style.items():
        r = E[E.features == feat].set_index("protocol")
        a.plot([0, 1], [r.loc["P1", "bacc"], r.loc["P2", "bacc"]], color=col, lw=2, marker="o", ms=5, mec="white")
        for x, p in zip((0, 1), ("P1", "P2")):
            a.plot([x, x], [r.loc[p, "lo"], r.loc[p, "hi"]], color=col, lw=1, alpha=0.6)
        nudge = {"Spectra (160 bands)": 0.012, "Spectra, top-3 bands": -0.014}.get(lab, 0)
        a.text(1.06, r.loc["P2", "bacc"] + nudge, lab, va="center", fontsize=7.5, color=INK)
    a.axhline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    a.set_xticks([0, 1], ["Plant-grouped (P1)", "Session held out (P2)"])
    a.set_xlim(-0.2, 1.65)
    a.set_ylim(0.3, 0.9)
    a.set_ylabel("Balanced accuracy (95 % CI)")
    IA = pd.read_csv(TABLES / "potato_physiology" / "posthoc_interaction_modality_by_protocol.csv").iloc[0]
    a.set_title(f"(a) Potato-NW: modality × protocol interaction {IA.estimate:+.2f} ({IA.lo:.2f}–{IA.hi:.2f})",
                loc="left", fontsize=9)
    a.grid(axis="x", visible=False)
    rows = [("VNIR spectra, random 5-fold", "lettuce_spec_LR", BLUE), ("VNIR spectra, growout held out", "lettuce_spec_LE", BLUE),
            ("Metabolome, growout held out", "lettuce_met_LE", AQUA), ("Transcriptome, growout held out", "lettuce_rna_LE", AQUA)]
    for i, (lab, hid, col) in enumerate(rows[::-1]):
        r = H.loc[hid]
        _dotci(b, i, r.bacc_recomputed, r.ci_lo, r.ci_hi, col)
        b.text(r.ci_hi + 0.012, i, f"{r.bacc_recomputed:.2f}", va="center", fontsize=7.5, color=INK2)
    b.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    b.axvline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    b.set_xlim(0.45, 1.0)
    b.set_xlabel("Balanced accuracy (95 % CI), DAT 5 + 14")
    b.set_title("(b) Lettuce: omics vs spectra, same plants", loc="left", fontsize=9)
    b.grid(axis="y", visible=False)
    if e5.exists():
        T = pd.read_csv(e5).iloc[0]
        Dr = pd.read_csv(TABLES / "maize_physiology" / "interaction_DR.csv").iloc[0]
        rows = [("Potato-NW (post-hoc)", IA.estimate, IA.lo, IA.hi, ORANGE),
                ("Maize TF-B104 (pre-specified, E5)", T.estimate, T.lo, T.hi, BLUE),
                ("Maize DR (pre-specified, E5)", Dr.estimate, Dr.lo, Dr.hi, BLUE)]
        for i, (lab, v, lo, hi, col) in enumerate(rows[::-1]):
            _dotci(c, i, v, lo, hi, col)
            c.text(hi + 0.02, i, f"{v:+.2f}", va="center", fontsize=7.5, color=INK2)
        c.axvline(0, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
        c.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
        c.set_xlim(-0.3, 0.6)
        c.set_xlabel("Modality × protocol interaction (95 % CI)")
        c.set_title("(c) Interaction did not replicate in maize", loc="left", fontsize=9)
        c.grid(axis="y", visible=False)
    else:
        fig.tight_layout()
    fig.text(0.01, -0.13 if e5.exists() else -0.07, "(a) Fixed L2 logistic regression; dimension reduction fitted inside training folds (post-hoc). Interaction = "
             "(phys − spec at P2) − (phys − spec at P1), canonical predictions,\nplant-cluster bootstrap; post-hoc and conditional on the "
             "three observed sessions. Matching dimensions controls feature count, not capacity or mechanism.\n"
             "(b) Canonical nested results. Spectral accuracy cannot be separated from record structure (Fig. C2a); omics were "
             "normalised upstream by the authors.\n"
             "(c) Same estimand: (phys − spec)[time/session held out] − (phys − spec)[plant/pot-grouped]; maize CIs from 5,000 pot-cluster "
             "resamples; maize TF 74 rows, 24 pots; DR 144 rows, 26 pots.", fontsize=7, color=INK2)
    save(fig, "figC3_representation")


def fig_c4_calibration():
    """C4: per-domain ranking vs thresholded accuracy, and reliability for selected protocols."""
    D = pd.read_csv(TABLES / "calibration" / "calibration_per_domain.csv")
    R = pd.read_csv(TABLES / "calibration" / "reliability_bins.csv")
    shift = D[~D.protocol.str.contains("grouped|random")].dropna(subset=["auc"]).copy()
    shift["lab"] = shift.dataset + " · " + shift.protocol.str.split(" ").str[0] + " · " + shift.domain.astype(str)
    shift = shift.sort_values(["dataset", "protocol", "domain"]).reset_index(drop=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, max(4.2, 0.17 * len(shift))), gridspec_kw={"width_ratios": [1.3, 1]})
    for i, r in shift[::-1].reset_index(drop=True).iterrows():
        col = ORANGE if "reversal" in r["class"] else (NEUTRAL if "no ranking" in r["class"] else BLUE)
        a.plot([r.auc_lo, r.auc_hi], [i, i], color=col, lw=1.6, solid_capstyle="round")
        a.scatter([r.auc], [i], s=18, color=col, zorder=3, edgecolor="white", linewidth=0.8)
        a.scatter([r.bacc_05], [i], s=22, marker="|", color=INK, zorder=4)
    a.set_yticks(range(len(shift)), shift.lab[::-1], fontsize=6)
    a.axvline(0.5, color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    a.set_xlim(0, 1)
    a.set_xlabel("AUC per held-out domain (dot, 95 % CI); balanced accuracy at p = 0.5 (tick)")
    a.set_title("(a) Ranking retained (blue), absent (grey), reversed (orange)", loc="left", fontsize=9)
    a.grid(axis="y", visible=False)
    pick = [("Potato-NW spectra", "P2 unseen session", BLUE), ("Maize", "M-X TF->DR", ORANGE),
            ("Lettuce spectra", "L-E unseen growout", AQUA)]
    b.plot([0, 1], [0, 1], color=NEUTRAL, lw=1, ls=(0, (3, 2)))
    for ds, pr, col in pick:
        g = R[(R.dataset == ds) & (R.protocol == pr)]
        b.plot(g.bin_mean_p, g.obs_freq, color=col, lw=2, marker="o", ms=4, mec="white", label=f"{ds}, {pr}")
    b.set_xlim(0, 1)
    b.set_ylim(0, 1)
    b.set_xlabel("Mean predicted probability of drought (decile bins)")
    b.set_ylabel("Observed drought frequency")
    b.set_title("(b) Reliability under shift (source-only LR)", loc="left", fontsize=9)
    b.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    save(fig, "figC4_ranking_calibration")


def fig_c5_framework():
    """C5: the four-part validity checklist and deployment tiers (schematic)."""
    fig, ax = plt.subplots(figsize=(10, 5.4))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.3, 5)
    cols = [("A  Evaluation validity", ["Unit of analysis", "Boundary ladder", "Shared-resource boundary*",
                                        "Paired contrasts", "Training-only selection", "Structure audit", "Power / floor"]),
            ("B  Biological validity", ["Verified pre-treatment control", "Metadata-only baseline", "Restricted permutation",
                                        "Label physiology", "Development dependence", "Provenance",
                                        "Nuisance-channel baselines*"]),
            ("C  Representation validity", ["Cross-modality, same units", "Dimension control", "Variance partition",
                                            "Direction stability"]),
            ("D  Deployment validity", ["D0 source-only", "D1 unlabelled target", "D2 known controls", "D3 few-shot labels",
                                        "D4 in-domain retraining"])]
    for j, (head, items) in enumerate(cols):
        x = 0.1 + j * 2.5
        ax.add_patch(plt.Rectangle((x, 4.2), 2.3, 0.55, color=[BLUE, ORANGE, AQUA, "#707070"][j]))
        ax.text(x + 0.08, 4.47, head, va="center", color="white", fontsize=8.2, weight="bold")
        for i, it in enumerate(items):
            new = it.endswith("*")
            ax.add_patch(plt.Rectangle((x, 3.6 - i * 0.55), 2.3, 0.45, facecolor="#eefaf6" if new else "white",
                                       edgecolor=AQUA if new else "#cfcfcf"))
            ax.text(x + 0.1, 3.82 - i * 0.55, it, va="center", fontsize=7.6 if len(it) > 28 else 8)
    ax.text(0.1, 0.05, "* Added from the prospective sugar beet case (E6): acquisition-nuisance baselines (calibration reference, "
            "background, canopy size, position)\nand grouping by shared acquisition resources (e.g. one reference per bed row and "
            "run) so that no test observation shares a resource with training.\nPer held-out domain: ranking (retained | none | reversed); threshold instability; actual prevalence change; "
            "predicted-positive-rate discrepancy;\ncalibration-in-the-large offset; slope. Results from different D-tiers are never "
            "compared without their label.",
            fontsize=7.5, color=INK2, va="top")
    save(fig, "figC5_framework")


def fig_c6_datasets():
    """C6: dataset and design overview; which boundaries each dataset allows us to test."""
    ds = ["Weeds", "Potato-NW", "Potato-CV", "Lettuce", "Maize", "Sugar beet (E6)"]
    meta = ["2 species, 5 treatments; no plant IDs", "70 plants × 3 sessions; spectra + gas exchange; 2021",
            "47 plants × 5 sessions; 2 cultivars; 2022", "156 plants, 3 growouts; spectra + RNA + metabolome; 2024",
            "TF 8 inbreds (942 pot-days) + DR (162); gas exchange (E5); 2019",
            "24 of 216 plants × 21 days; 3 beds, bed = treatment, 1 control bed; 2025"]
    bounds = ["Plant", "Session / time", "Genotype / cultivar", "Experiment / growout", "Onset / day-0 control",
              "Verified pre-treatment", "Physiology / omics", "Shared acquisition resource"]
    M = np.array([[0, 1, 0, 0, 0, 0, 0, 0],
                  [1, 1, 0, 0, 0, 0, 1, 0],
                  [1, 1, 1, 0, 0, 0, 0, 0],
                  [1, 0, 0, 1, 1, 0, 1, 0],
                  [1, 1, 1, 1, 1, 0, 1, 0],
                  [1, 1, 0, 0, 0, 1, 0, 1]])
    fig, ax = plt.subplots(figsize=(11, 3.4))
    for i in range(len(ds)):
        for j in range(len(bounds)):
            if M[i, j]:
                ax.scatter(j, i, s=90, color=BLUE, edgecolor="white", zorder=3)
            else:
                ax.scatter(j, i, s=30, facecolor="white", edgecolor=NEUTRAL, zorder=3)
    ax.set_xticks(range(len(bounds)), bounds, rotation=20, ha="right")
    ax.set_yticks(range(len(ds)), [f"{d}  —  {m}" for d, m in zip(ds, meta)])
    ax.invert_yaxis()
    ax.set_xlim(-0.5, len(bounds) - 0.5)
    ax.grid(axis="y", visible=False)
    ax.set_title("Which validity boundaries each dataset permits (filled = tested)", loc="left", fontsize=9)
    fig.tight_layout()
    fig.text(0.01, -0.12, "Laboratory boundary: assessed only by comparing datasets from five laboratories, never within one model. "
             "Weeds sessions are not repeated measures of identified plants.\nOnset / day-0 control: lettuce DAT 0 and maize "
             "day 0 are not verified as strictly pre-treatment. Sugar beet: bed and treatment are completely confounded, so bed vs "
             "treatment is non-identifiable;\nphysiology (2 turgor clips among the drawn plants) and thermal data were not "
             "analysable within the approved transfer.", fontsize=7.5, color=INK2)
    save(fig, "figC6_datasets_design")


NEUTRAL_NAMES = {"potato 2024": "Potato-NW", "potato 2024 physiology": "Potato-NW physiology",
                 "potato 2021": "Potato-CV"}


def _fmt(v, lo, hi):
    return f"{v:.3f} ({lo:.3f}–{hi:.3f})"


def results_table() -> pd.DataFrame:
    """Development datasets (headline recompute), E5 (pre-specified) and E6 (prospective; post-review
    sensitivity rows labelled). Potato datasets carry their neutral names."""
    H = pd.read_csv(C / "headline_recompute.csv")
    H["dataset"] = H.dataset.replace(NEUTRAL_NAMES)
    H["bacc_ci"] = H.apply(lambda r: _fmt(r.bacc_recomputed, r.ci_lo, r.ci_hi), axis=1)
    H["status"] = "development dataset"
    T = H[["dataset", "boundary", "n_rows", "ci_unit", "bacc_ci", "status", "source"]].copy()
    extra = []
    m = TABLES / "maize_physiology" / "metrics_TF.csv"
    if m.exists():
        E = pd.read_csv(m)
        for feat in ("physiology", "spectra"):
            for prot in ("T1 pot-grouped", "T2 unseen time block"):
                r = E[(E.features == feat) & (E.protocol == prot)].iloc[0]
                extra.append({"dataset": f"maize TF-B104 {feat} (E5)", "boundary": prot, "n_rows": r.n_rows,
                              "ci_unit": "pot", "bacc_ci": _fmt(r.bacc, r.bacc_lo, r.bacc_hi),
                              "status": "pre-specified (E5)", "source": "outputs/tables/maize_physiology/metrics_TF.csv"})
    sb = TABLES / "sugarbeet" / "results.csv"
    if sb.exists():
        R = pd.read_csv(sb)
        for r in R.itertuples():
            extra.append({"dataset": "sugar beet (E6)", "boundary": r.analysis, "n_rows": r.n_rows, "ci_unit": "plant (bed-stratified)",
                          "bacc_ci": _fmt(r.bacc, r.lo, r.hi), "status": "prospective (E6 frozen plan)",
                          "source": "outputs/tables/sugarbeet/results.csv"})
    ra = TABLES / "sugarbeet" / "refaware_results.csv"
    if ra.exists():
        A = pd.read_csv(ra)
        A = A[(A.status == "evaluated") & A.boundary.isin(["RG bed-row grouped", "RD unseen row + unseen day"])]
        for r in A.itertuples():
            extra.append({"dataset": "sugar beet (E6)", "boundary": f"{r.window} | {r.features} | {r.boundary}",
                          "n_rows": r.n_rows, "ci_unit": "bed row (bed-stratified)", "bacc_ci": _fmt(r.bacc, r.row_lo, r.row_hi),
                          "status": "post-review sensitivity (not prospective)",
                          "source": "outputs/tables/sugarbeet/refaware_results.csv"})
    T = pd.concat([T, pd.DataFrame(extra)], ignore_index=True)
    T.to_csv(C / "results_table.csv", index=False)
    with open(C / "results_table.md", "w") as f:
        f.write("| Dataset | Boundary | Rows | CI unit | Balanced accuracy (95 % CI) | Status |\n|---|---|---|---|---|---|\n")
        for r in T.itertuples(index=False):
            f.write(f"| {r.dataset} | {str(r.boundary).replace(' | ', '; ')} | {r.n_rows} | {r.ci_unit} | {r.bacc_ci} | {r.status} |\n")
    return T


def fig_readme_pretreatment():
    """Compact README figure: sugar beet pre-treatment separation, plant-grouped vs bed-row grouped.

    Reads outputs/tables/sugarbeet/refaware_results.csv only. Plant-grouped intervals are
    plant-cluster, bed-row intervals are row-cluster, as in the E6 report.
    """
    R = pd.read_csv(TABLES / "sugarbeet" / "refaware_results.csv")
    R = R[R.window == "pre"].set_index(["features", "boundary"])
    inputs = [("Plant spectra", "S plant spectra"),
              ("Calibration reference only", "R gray reference only"),
              ("Uncorrected values,\nreference-independent mask", "U2 uncorrected values, reference-independent mask"),
              ("Background pixels", "G background only"),
              ("Canopy size", "Z canopy size only")]
    boundaries = [("Plant-grouped", "P plant-grouped (original)", "plant", BLUE, -0.13),
                  ("Bed-row grouped", "RG bed-row grouped", "row", AQUA, 0.13)]
    fig, ax = plt.subplots(figsize=(6.6, 3.0))
    for i, (_, feat) in enumerate(inputs):
        for _, b, ci, color, dy in boundaries:
            r = R.loc[(feat, b)]
            _dotci(ax, i + dy, r.bacc, r[f"{ci}_lo"], r[f"{ci}_hi"], color, size=30)
            ax.text(r[f"{ci}_hi"] + 0.008, i + dy, f"{r.bacc:.2f}", va="center", fontsize=7, color=INK2)
    ax.axvline(0.5, color=NEUTRAL, ls="--", lw=0.9, zorder=1)
    ax.set_yticks(range(len(inputs)), [lab for lab, _ in inputs])
    ax.invert_yaxis()
    ax.set_xlim(0.4, 0.95)
    ax.set_xlabel("Balanced accuracy before irrigation was stopped (95 % CI)")
    ax.grid(axis="y", visible=False)
    for lab, _, _, color, _ in boundaries:
        ax.plot([], [], color=color, lw=2, marker="o", label=lab)
    ax.legend(loc="lower right", fontsize=7.5)
    ax.set_title("Sugar beet, pre-treatment negative controls (dashed line: chance)", loc="left", fontsize=9)
    os.makedirs(FIGURES / "readme", exist_ok=True)
    fig.savefig(FIGURES / "readme" / "sugarbeet_pretreatment.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("figure readme/sugarbeet_pretreatment")


def make_all(include_calibration: bool = True):
    fig_c1_protocols()
    fig_c2_negative_controls()
    fig_c3_representation()
    fig_c5_framework()
    fig_c6_datasets()
    if include_calibration:
        fig_c4_calibration()
    results_table()
