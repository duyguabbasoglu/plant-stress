"""Paper figures and human-readable tables, built ONLY from saved tables.

Main figures  -> outputs/figures/            (png + pdf)
Supplement    -> outputs/figures/supplement/
Main tables   -> outputs/tables/*.csv

Every plotted number is read from a table under outputs/tables; nothing is
recomputed from models here, so figures and tables cannot disagree.
"""

from __future__ import annotations

import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

from plant_stress.evaluation.protocols import SHARED_DATES  # noqa: E402
from plant_stress.features.representations import REP_LABEL  # noqa: E402
from plant_stress.utils.common import FIGURES, FIGURES_SUPP, TABLES, TABLES_ERRORS, TABLES_SHIFT  # noqa: E402

T = TABLES
SH = TABLES_SHIFT

C = {"AS": "#0173B2", "LM": "#DE8F05", "AS->LM": "#0173B2", "LM->AS": "#DE8F05", "potato": "#029E73"}
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "legend.fontsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "font.family": "DejaVu Sans"})
TERM_COLORS = {"session": "#E69F00", "treatment": "#56B4E9", "session x treatment": "#CC79A7",
               "plant within treatment": "#009E73", "water": "#0072B2", "nematode (+ water x nematode)": "#9fd8c4",
               "species": "#D55E00", "date": "#F0E442", "interactions": "#999999", "residual": "#DDDDDD"}


def save(fig, name, supplement=False):
    out = FIGURES_SUPP if supplement else FIGURES
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("figure", name)


def write_table(df: pd.DataFrame, name: str):
    os.makedirs(T, exist_ok=True)
    df.to_csv(os.path.join(T, f"{name}.csv"), index=False)
    print("table", name, df.shape)


def rd(path, **kw):
    p = os.path.join(T, path)
    return pd.read_csv(p, **kw) if os.path.exists(p) else None


def ci_str(lo, hi):
    return "" if pd.isna(lo) else f"[{lo:.3f}, {hi:.3f}]"


# ==========================================================================
def fig1_design():
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")
    dates = {"2025-01-06": 6, "2025-01-09": 9, "2025-01-15": 15, "2025-01-24": 24, "2025-02-05": 36, "2025-03-03": 62}
    x = lambda d: 8 + dates[d] * 0.95  # noqa: E731
    for y, sp, ds in [(52, "AS", list(dates)[:5]), (44, "LM", ["2025-01-24", "2025-02-05", "2025-03-03"])]:
        ax.plot([8, 70], [y, y], color="#bbb", lw=1)
        ax.text(1, y, {"AS": "Sowthistle\n150 acq.", "LM": "Mallow\n90 acq."}[sp], va="center", fontsize=7)
        for d in ds:
            shared = d in SHARED_DATES
            ax.scatter(x(d), y, s=70, color=C[sp], edgecolor="k" if shared else "none", lw=1.2, zorder=3)
    for d in SHARED_DATES:
        ax.axvspan(x(d) - 1.3, x(d) + 1.3, ymin=0.68, ymax=0.93, color="#eee", zorder=0)
        ax.text(x(d), 57.5, d[5:], ha="center", fontsize=6.5)
    ax.text(x("2025-03-03"), 38.5, "03-03", ha="center", fontsize=6.5)
    ax.text(74, 48, "6 plants × 5 treatments\nper session\n(plant IDs not published)", fontsize=6.5, va="center")
    ax.text(40, 36, "shared acquisition dates (outlined)", ha="center", fontsize=6.5, style="italic")
    lad = [("S0/S0p", "same species\nrandom or\nproxy-plant split", "diagnostic"),
           ("S1", "same species\nunseen\nsession", "temporal"),
           ("S2", "cross species\nshared date\nin source", "species"),
           ("S3", "cross species\nshared date\nremoved", "species × date"),
           ("S5", "cross species\nfull target\ndomain", "full")]
    for i, (k, lab, sh) in enumerate(lad):
        x0 = 2 + i * 19.6
        shade = plt.cm.Greys(0.12 + 0.13 * i)
        ax.add_patch(FancyBboxPatch((x0, 6), 17.5, 22, boxstyle="round,pad=0.4", fc=shade, ec="#555", lw=0.6))
        ax.text(x0 + 8.75, 24, k, ha="center", fontsize=9, weight="bold")
        ax.text(x0 + 8.75, 16, lab, ha="center", va="center", fontsize=6.5)
        ax.text(x0 + 8.75, 8.3, f"shift: {sh}", ha="center", fontsize=6, style="italic")
        if i < 4:
            ax.annotate("", (x0 + 19.4, 17), (x0 + 17.9, 17), arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.text(50, 1.5, "increasing distribution shift  →   (S4: forward temporal extrapolation; S2m: size-matched S2 control)",
            ha="center", fontsize=6.5)
    ax.text(50, 31.5, "Every protocol: acquisition-indivisible splits; model family + hyperparameters selected by LOSO on training rows only",
            ha="center", fontsize=6.5)
    save(fig, "fig1_design_taxonomy")


def fig2_ladder(rep="mean_spectrum"):
    L = rd(f"shift/shift_ladder_{rep}.csv")
    if L is None:
        return
    L = L[~L.level.str.startswith("L2m")]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=False)
    names = ["L0\nS0 random", "L1\nS1 unseen\nsession", "L2\nS2 cross-sp.\nshared date", "L3\nS3 cross-sp.\nunseen date", "L4\nS5 full\ndomain"]
    for ax, task, chance in zip(axes, ["five_way", "binary"], [0.2, 0.5]):
        for k, dirn in enumerate(["AS->LM", "LM->AS"]):
            s = L[(L.task == task) & (L.direction == dirn)].sort_values("level")
            xs = np.arange(len(s)) + (k - 0.5) * 0.18
            ax.errorbar(xs, s.bacc, yerr=[s.bacc - s.ci_acq_lo, s.ci_acq_hi - s.bacc], fmt="o-", color=C[dirn], lw=1, ms=4,
                        capsize=2, label=f"target {dirn.split('->')[1]} (source {dirn.split('->')[0]} for L2–L4)")
        ax.axhline(chance, ls=":", color="k", lw=0.8)
        ax.set_xticks(range(5)); ax.set_xticklabels(names, fontsize=6)
        ax.set_ylabel("Balanced accuracy"); ax.set_title({"five_way": "5-way treatment", "binary": "control vs stressed"}[task], loc="left")
    axes[0].legend(loc="upper right", frameon=False)
    fig.text(0.01, -0.04, "L0–L3 evaluated on identical target acquisitions (both shared dates); L4 on all target sessions. "
             "95% CI: acquisitions resampled within session. Source-selected models only.", fontsize=6)
    fig.tight_layout()
    save(fig, "fig2_shift_ladder")


def fig3_leakage():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1.1, 1.1, 1.3]})
    M = rd("shift/shift_metrics_mean_spectrum.csv")
    for ax, task, chance in zip(axes[:2], ["five_way", "binary"], [0.2, 0.5]):
        for k, sp in enumerate(["AS", "LM"]):
            v = []
            for p in ["S0", "S0p", "S1"]:
                r = M[(M.task == task) & (M.protocol == p) & (M.direction == sp) & (M.scope == "pooled")].iloc[0]
                v.append(r)
            xs = np.arange(3) + (k - 0.5) * 0.35
            ax.bar(xs, [r.bacc for r in v], 0.33, color=C[sp], label=sp, alpha=0.9,
                   yerr=[[r.bacc - r.ci_acq_lo for r in v], [r.ci_acq_hi - r.bacc for r in v]], error_kw=dict(lw=0.7, capsize=2))
        ax.axhline(chance, ls=":", color="k", lw=0.8)
        ax.set_xticks(range(3)); ax.set_xticklabels(["random", "proxy-plant\ngrouped", "session\nheld out"], fontsize=6.5)
        ax.set_title(f"Weeds · {'5-way' if task == 'five_way' else 'binary'}", loc="left"); ax.set_ylim(0, 1)
    axes[0].set_ylabel("Balanced accuracy"); axes[0].legend(frameon=False)
    Pm = rd("potato/potato_metrics.csv")
    if Pm is not None:
        ax = axes[2]
        order = ["P0", "P1", "P2", "P4"]
        for k, task in enumerate(["water_binary", "treatment10"]):
            s = Pm[(Pm.sensor == "vnir") & (Pm.task == task) & (Pm.scope == "pooled")].set_index("protocol").loc[order]
            xs = np.arange(4) + (k - 0.5) * 0.35
            ax.bar(xs, s.bacc, 0.33, color=["#029E73", "#9fd8c4"][k], label={"water_binary": "water deficit (chance .5)", "treatment10": "10-way (chance .1)"}[task],
                   yerr=[s.bacc - s.ci_plant_lo, s.ci_plant_hi - s.bacc], error_kw=dict(lw=0.7, capsize=2))
        ax.axhline(0.5, ls=":", color="k", lw=0.8); ax.axhline(0.1, ls=":", color="grey", lw=0.8)
        ax.set_xticks(range(4)); ax.set_xticklabels(["random", "TRUE plant\ngrouped", "session\nheld out", "unseen plant\n+ session"], fontsize=6.5)
        ax.set_title("External potato (VNIR)", loc="left"); ax.set_ylim(0, 1); ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    save(fig, "fig3_random_vs_identity_vs_session")


def fig4_representations():
    A = rd("representations/representation_ablation.csv")
    Pd = rd("representations/representation_paired_vs_mean.csv")
    if A is None or Pd is None:
        return
    cells = [("five_way", "S1", "AS"), ("five_way", "S1", "LM"), ("five_way", "S5", "AS->LM"), ("five_way", "S5", "LM->AS")]
    reps = [r for r in REP_LABEL if r in set(A.rep)]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.6), sharey=True)
    for ax, (task, proto, dirn) in zip(axes, cells):
        s = A[(A.task == task) & (A.protocol == proto) & (A.direction == dirn)].set_index("rep")
        ys = np.arange(len(reps))[::-1]
        for y, r in zip(ys, reps):
            if r not in s.index:
                continue
            row = s.loc[r]
            sig = Pd[(Pd.rep == r) & (Pd.task == task) & (Pd.protocol == proto) & (Pd.direction == dirn)]
            col = "k" if r == "mean_spectrum" else ("#C44E52" if len(sig) and sig.iloc[0].ci_excludes_0 else "#777")
            ax.errorbar(row.bacc, y, xerr=[[row.bacc - row.ci_acq_lo], [row.ci_acq_hi - row.bacc]], fmt="o", color=col, ms=3.5, capsize=1.5, lw=0.8)
        base = s.loc["mean_spectrum"].bacc
        ax.axvline(base, color="k", lw=0.6, alpha=0.5); ax.axvline(0.2, ls=":", color="k", lw=0.8)
        ax.set_title(f"{proto} {dirn}", loc="left"); ax.set_xlim(0, 0.85)
        ax.set_xlabel("Bal. acc. (5-way)")
    axes[0].set_yticks(np.arange(len(reps))[::-1]); axes[0].set_yticklabels([REP_LABEL[r] for r in reps], fontsize=6.5)
    fig.text(0.01, -0.03, "Red: paired bootstrap Δ vs ROI mean excludes 0 on identical rows. Vertical line: ROI-mean baseline; dotted: chance.", fontsize=6)
    fig.tight_layout()
    save(fig, "fig4_representation_comparison")


def fig5_same_vs_unseen_date(reps=("mean_spectrum", "dist_all", "spatial", "dist_all+spatial")):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    for ax, dirn in zip(axes, ["AS->LM", "LM->AS"]):
        xt = []
        for i, rep in enumerate(reps):
            M = rd(f"shift/shift_metrics_{rep}.csv")
            if M is None:
                continue
            for j, d in enumerate(SHARED_DATES):
                g = {p: M[(M.task == "five_way") & (M.protocol == p) & (M.direction == dirn) & (M.scope == f"date={d}")] for p in ["S2", "S3"]}
                if any(len(v) == 0 for v in g.values()):
                    continue
                x0 = i * 2.6 + j * 1.1
                ax.plot([x0 - 0.25, x0 + 0.25], [g["S2"].bacc.iloc[0], g["S3"].bacc.iloc[0]], "-", color="#999", lw=0.8)
                ax.errorbar(x0 - 0.25, g["S2"].bacc.iloc[0], yerr=[[g["S2"].bacc.iloc[0] - g["S2"].ci_acq_lo.iloc[0]], [g["S2"].ci_acq_hi.iloc[0] - g["S2"].bacc.iloc[0]]], fmt="o", color=C[dirn], ms=4, capsize=1.5, lw=0.7)
                ax.errorbar(x0 + 0.25, g["S3"].bacc.iloc[0], yerr=[[g["S3"].bacc.iloc[0] - g["S3"].ci_acq_lo.iloc[0]], [g["S3"].ci_acq_hi.iloc[0] - g["S3"].bacc.iloc[0]]], fmt="s", mfc="white", color=C[dirn], ms=4, capsize=1.5, lw=0.7)
                xt.append((x0, f"{REP_LABEL[rep]}\n{d[5:]}"))
        ax.axhline(0.2, ls=":", color="k", lw=0.8)
        ax.set_xticks([x for x, _ in xt]); ax.set_xticklabels([lab for _, lab in xt], fontsize=5.5, rotation=40, ha="right")
        ax.set_title(f"{dirn}: ● shared date in source (S2)  □ date removed (S3)", loc="left", fontsize=7.5)
    axes[0].set_ylabel("Balanced accuracy (5-way)")
    fig.tight_layout()
    save(fig, "fig5_same_date_vs_unseen_date")


def fig6_learned():
    D6 = rd("deep/learned_models_summary.csv")
    S6 = rd("deep/learned_models_seed_level.csv")
    A = rd("representations/representation_ablation.csv")
    if D6 is None:
        return
    cells = [("S1", "AS"), ("S1", "LM"), ("S3", "AS->LM"), ("S3", "LM->AS"), ("S5", "AS->LM"), ("S5", "LM->AS")]
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    classical = ["mean_spectrum", "dist_all", "spatial", "dist_all+spatial"]
    marks = {"mean_spectrum": ("k", "D"), "dist_all": ("#56B4E9", "^"), "spatial": ("#CC79A7", "v"), "dist_all+spatial": ("#E69F00", "P")}
    for i, (proto, dirn) in enumerate(cells):
        for j, model in enumerate(["mil", "cnn"]):
            s = S6[(S6.model == model) & (S6.task == "five_way") & (S6.protocol == proto) & (S6.direction == dirn)]
            x = i + (j - 0.5) * 0.25
            ax.scatter([x] * len(s), s.bacc, s=12, color=["#009E73", "#D55E00"][j], alpha=0.6, label=None)
            if len(s):
                ax.hlines(s.bacc.mean(), x - 0.1, x + 0.1, color=["#009E73", "#D55E00"][j], lw=2,
                          label={"mil": "MIL (seeds; bar = mean)", "cnn": "PCA-patch CNN (seeds; bar = mean)"}[model] if i == 0 else None)
        if A is not None:
            for k, rep in enumerate(classical):
                r = A[(A.rep == rep) & (A.task == "five_way") & (A.protocol == proto) & (A.direction == dirn)]
                if len(r):
                    ax.scatter(i + 0.32, r.bacc.iloc[0], marker=marks[rep][1], color=marks[rep][0], s=18, label=REP_LABEL[rep] if i == 0 else None, zorder=3)
    ax.axhline(0.2, ls=":", color="k", lw=0.8)
    ax.set_xticks(range(len(cells))); ax.set_xticklabels([f"{p}\n{d}" for p, d in cells])
    ax.set_ylabel("Balanced accuracy (5-way)")
    ax.legend(frameon=False, fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    save(fig, "fig6_learned_vs_classical")


def fig7_variance_partition():
    V = rd("variance_partition/variance_partition_terms.csv")
    B = rd("variance_partition/variance_partition_per_band.csv")
    if V is None:
        return
    V = V[(V.input == "snv_bandz") & (V.partition == "main")]
    bars = [("weeds", "annual_sowthistle", "Sowthistle\n(5 sessions)"), ("weeds", "little_mallow", "Mallow\n(3 sessions)"),
            ("weeds", "shared_dates_both_species", "Both species,\n2 shared dates"), ("potato", "all_plants", "Potato\n(true plant IDs)")]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    seen, labels = set(), []
    for i, (ds, scope, lab) in enumerate(bars):
        s = V[(V.dataset == ds) & (V.scope == scope)]
        labels.append(lab)
        left = 0.0
        for grp, frac in s.groupby("plot_group", sort=False).ss_fraction.sum().items():
            ax.barh(i, frac, left=left, color=TERM_COLORS.get(grp, "#777"), edgecolor="white", lw=0.5,
                    label=grp if grp not in seen else None)
            if frac > 0.06:
                ax.text(left + frac / 2, i, f"{frac:.2f}", ha="center", va="center", fontsize=5.5)
            seen.add(grp)
            left += frac
    ax.set_yticks(range(len(bars))); ax.set_yticklabels(labels, fontsize=6.5); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xlabel("share of total spectral variance (SNV, bands z-scored)")
    ax.set_title("Variance partition", loc="left")
    ax.legend(frameon=False, fontsize=5.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    ax = axes[1]
    if B is not None:
        for (ds, scope, term, sp), ls in [(("weeds", "annual_sowthistle", "session", "AS"), "-"), (("weeds", "annual_sowthistle", "treatment", "AS"), "--"),
                                         (("weeds", "little_mallow", "session", "LM"), "-"), (("weeds", "little_mallow", "treatment", "LM"), "--"),
                                         (("potato", "all_plants", "session", "potato"), "-"), (("potato", "all_plants", "water", "potato"), "--")]:
            q = B[(B.dataset == ds) & (B.scope == scope) & (B.term == term)]
            if len(q):
                ax.plot(q.wavelength_nm, q.ss_fraction, ls=ls, color=C[sp], lw=1, label=f"{sp} {term}")
        ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("per-band share of variance")
        ax.set_title("Per wavelength (— session, -- treatment/water)", loc="left", fontsize=7.5)
        ax.legend(frameon=False, fontsize=5.5, ncol=2)
    fig.tight_layout()
    save(fig, "fig7_spectral_variance_partition")


def figS3_water_probe():
    tr = rd("probe/probe_trajectories.csv")
    E = rd("probe/probe_effects.csv")
    if tr is None:
        return
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.4, 1, 1]})
    cols = {"standard": "#4C72B0", "drought": "#C44E52", "overwater": "#55A868", "highfert": "#8172B2", "lowfert": "#CCB974"}
    order = ["2025-01-06", "2025-01-09", "2025-01-15", "2025-01-24", "2025-02-05", "2025-03-03"]
    s = tr[tr.feature == "WBI_meanspec"]
    for sp, ls, mk in [("annual_sowthistle", "-", "o"), ("little_mallow", "--", "s")]:
        for t, c in cols.items():
            q = s[(s.species == sp) & (s.treatment == t)].copy()
            q["x"] = q.session_date.map(order.index)
            q = q.sort_values("x")
            axes[0].errorbar(q.x, q["mean"], yerr=q.se, color=c, ls=ls, marker=mk, ms=3, lw=0.9, capsize=1.5,
                             label=t if sp == "annual_sowthistle" else None)
    for d in SHARED_DATES:
        axes[0].axvspan(order.index(d) - 0.3, order.index(d) + 0.3, color="#eee", zorder=0)
    axes[0].set_xticks(range(6)); axes[0].set_xticklabels([o[5:] for o in order], fontsize=6.5)
    axes[0].set_ylabel("WBI = R900/R970 (mean ± SE)"); axes[0].set_title("Trajectories (— AS, -- LM)", loc="left")
    axes[0].legend(frameon=False, fontsize=5.5, ncol=2)
    if E is not None:
        e = E[(E.feature == "WBI_meanspec") & (E.contrast == "drought-standard")].copy()
        for sp, ax in [("AS", axes[1]), ("LM", axes[2])]:
            q = e[e.species == sp].copy(); q["x"] = q.session_date.map(order.index); q = q.sort_values("x")
            ax.errorbar(q.x, q.hedges_g, yerr=[q.hedges_g - q.g_lo, q.g_hi - q.hedges_g], fmt="o", color=C[sp], capsize=2, ms=4, lw=0.8)
            ax.axhline(0, color="k", lw=0.6)
            ax.set_xticks(q.x); ax.set_xticklabels([d[5:] for d in q.session_date], fontsize=6.5)
            ax.set_title(f"{sp}: drought − standard (Hedges g)", loc="left", fontsize=7.5)
            ax.set_ylim(-6, 6)
    fig.tight_layout()
    save(fig, "figS3_water_probe", supplement=True)


def figS1_S2():
    from sklearn.metrics import confusion_matrix

    P = pd.read_csv(os.path.join(SH, "predictions_mean_spectrum.csv"), dtype=str).fillna("")
    labs = ["standard", "drought", "overwater", "highfert", "lowfert"]
    cells = [("S1", "annual_sowthistle", "annual_sowthistle", "S1 AS"), ("S1", "little_mallow", "little_mallow", "S1 LM"),
             ("S5", "annual_sowthistle", "little_mallow", "S5 AS→LM"), ("S5", "little_mallow", "annual_sowthistle", "S5 LM→AS")]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.2))
    rows = []
    for ax, (p, s, t, title) in zip(axes, cells):
        R = P[(P.task == "five_way") & (P.protocol == p) & (P.source == s) & (P.target == t)]
        cm = confusion_matrix(R.y_true, R.y_pred, labels=labs)
        cmn = cm / cm.sum(1, keepdims=True)
        ax.imshow(cmn, cmap="Blues", vmin=0, vmax=1)
        for i in range(5):
            for j in range(5):
                ax.text(j, i, cm[i, j], ha="center", va="center", fontsize=5.5, color="w" if cmn[i, j] > 0.5 else "k")
                rows.append({"cell": title, "true": labs[i], "pred": labs[j], "count": int(cm[i, j])})
        ax.set_xticks(range(5)); ax.set_yticks(range(5))
        ax.set_xticklabels([lab[:4] for lab in labs], fontsize=5.5, rotation=45); ax.set_yticklabels([lab[:4] for lab in labs], fontsize=5.5)
        ax.set_title(title, fontsize=7.5)
    fig.tight_layout()
    save(fig, "figS1_confusion_mean_spectrum", supplement=True)
    os.makedirs(TABLES_ERRORS, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(TABLES_ERRORS, "confusion_counts_mean_spectrum.csv"), index=False)
    N = rd("shift/perm_null_mean_spectrum.csv")
    V = rd("shift/source_validity_perm_mean_spectrum.csv")
    if N is not None:
        fig, axes = plt.subplots(1, 4, figsize=(7.2, 1.9))
        for ax, (sp, task) in zip(axes, [("AS", "five_way"), ("AS", "binary"), ("LM", "five_way"), ("LM", "binary")]):
            n = N[(N.species == sp) & (N.task == task)].null_bacc
            v = V[(V.species == sp) & (V.task == task)].iloc[0]
            ax.hist(n, bins=25, color="#bbb")
            ax.axvline(v.S1_nested_bacc, color="r", lw=1.2)
            ax.set_title(f"{sp} {task}: p={v.p_perm:.3f}", fontsize=7)
        fig.tight_layout()
        save(fig, "figS2_source_validity_permutation", supplement=True)


def figS4_per_session_errors():
    E = rd("error_analysis/per_session_errors.csv")
    if E is None:
        return
    E = E[E.test_session != "pooled"]
    panels = [("weeds", "five_way", ["S1"], ["AS", "LM"], "Weeds 5-way · S1 held-out session"),
              ("weeds", "five_way", ["S5"], ["AS->LM", "LM->AS"], "Weeds 5-way · S5 target session"),
              ("potato", "water_binary", ["P1", "P2", "P4"], ["potato"], "Potato water deficit (VNIR)")]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    pc = {"P1": "#9fd8c4", "P2": "#029E73", "P4": "#005f45"}
    for ax, (ds, task, protos, dirs, title) in zip(axes, panels):
        q = E[(E.dataset == ds) & (E.task == task) & E.protocol.isin(protos) & E.direction.isin(dirs)]
        series = [(p, d) for p in protos for d in dirs]
        sessions = sorted(q.test_session.astype(str).unique())
        pos = {v: i for i, v in enumerate(sessions)}
        for k, (p, d) in enumerate(series):
            s = q[(q.protocol == p) & (q.direction == d)].sort_values("test_session")
            if s.empty:
                continue
            xs = np.array([pos[str(v)] for v in s.test_session]) + (k - (len(series) - 1) / 2) * 0.2
            col = pc.get(p, C.get(d, "#777"))
            ax.errorbar(xs, s.bacc, yerr=[s.bacc - s.ci_lo, s.ci_hi - s.bacc], fmt="o", color=col, ms=3.5, capsize=1.5, lw=0.8,
                        label=p if ds == "potato" else d)
            for x_, y_, sh in zip(xs, s.ci_hi, s.dominant_pred_share):
                ax.text(x_, y_ + 0.02, f"{sh:.0%}", ha="center", fontsize=4.5, color="#555")
        ax.set_xticks(range(len(sessions))); ax.set_xticklabels([v[5:] if ds == "weeds" else v for v in sessions], fontsize=6)
        ax.axhline(float(q.chance.iloc[0]) if len(q) else 0.2, ls=":", color="k", lw=0.8)
        ax.set_ylim(0, 1.1); ax.set_title(title, loc="left", fontsize=7); ax.legend(frameon=False, fontsize=5.5)
    axes[0].set_ylabel("Balanced accuracy (95% CI)")
    fig.text(0.01, -0.02, "Numbers above points: share of test predictions falling in the most-predicted class (collapse indicator).", fontsize=6)
    fig.tight_layout()
    save(fig, "figS4_per_session_errors", supplement=True)


def make_figures():
    fig1_design(); fig2_ladder(); fig3_leakage(); fig4_representations(); fig5_same_vs_unseen_date()
    fig6_learned(); fig7_variance_partition(); figS1_S2(); figS3_water_probe(); figS4_per_session_errors()


# ==========================================================================
def make_tables():
    pm = rd("potato/potato_metadata.csv")
    t1 = [{"dataset": "Brunnengraeber et al. 2026 — annual sowthistle", "sensor": "Specim IQ VNIR, 201 QC bands (403–1000 nm)",
           "units": 150, "sessions": 5, "dates": "2025-01-06/09/15/24, 02-05", "treatments": 5, "plants_per_cell": 6,
           "true_plant_id": "no (imaging-order proxy only)", "repeated_measures": "same plants re-imaged each session (assumed)"},
          {"dataset": "Brunnengraeber et al. 2026 — little mallow", "sensor": "Specim IQ VNIR, 201 QC bands",
           "units": 90, "sessions": 3, "dates": "2025-01-24, 02-05, 03-03", "treatments": 5, "plants_per_cell": 6,
           "true_plant_id": "no (imaging-order proxy only)", "repeated_measures": "same plants re-imaged each session (assumed)"}]
    if pm is not None:
        t1.append({"dataset": "Lapajne et al. 2024 — potato (external)", "sensor": "HySpex VNIR-1600 (160 b) + SWIR-384 (288 b)",
                   "units": len(pm), "sessions": 3, "dates": "DAI 10, 40, 70 (2021)", "treatments": "10 (2 water × 5 nematode)",
                   "plants_per_cell": 7, "true_plant_id": "yes (Pot 1–70)", "repeated_measures": "each of 70 plants imaged at all 3 sessions"})
    write_table(pd.DataFrame(t1), "dataset_summary")

    t2 = pd.DataFrame([
        ("S0", "weeds", "random image split (5-fold)", "random", "none (diagnostic)", "no"),
        ("S0p", "weeds", "proxy-plant grouped 5-fold", "proxy-plant", "proxy identity only", "no"),
        ("S1", "weeds", "leave-one-session-out within species", "LOSO on training sessions", "temporal / session", "yes (in-domain)"),
        ("S4", "weeds", "train earliest k sessions → next / all later", "LOSO on training sessions", "forward temporal", "supplementary"),
        ("S2", "weeds", "all source sessions → target at shared date d", "LOSO on source", "species (acquisition day partly controlled)", "yes"),
        ("S2m", "weeds", "S2 with one other source session dropped (size-matched to S3)", "LOSO on source", "species, size control", "control"),
        ("S3", "weeds", "source without date d → target at d", "LOSO on source minus d", "species × unseen date", "yes"),
        ("S5", "weeds", "all source → all target", "LOSO on source", "full cross-species domain", "yes (comparison)"),
        ("P0", "potato", "random signature split", "random", "none", "diagnostic"),
        ("P0w", "potato", "within-session plant CV", "random within session", "none (same-time)", "diagnostic"),
        ("P1", "potato", "TRUE plant-grouped 7-fold", "plant-grouped", "unseen plants, seen sessions", "yes"),
        ("P2", "potato", "leave-one-session-out", "LOSO", "temporal (plants recur)", "yes"),
        ("P3", "potato", "forward DAI10→40, DAI10+40→70", "plant/LOSO", "forward temporal", "yes"),
        ("P4", "potato", "unseen plant AND unseen session", "plant×session", "identity + temporal", "yes"),
        ("P4f", "potato", "forward + unseen plants", "plant(/session)", "identity + forward temporal", "yes"),
    ], columns=["protocol", "dataset", "train → test", "inner model selection", "shift measured", "headline"])
    write_table(t2, "protocols")

    M = pd.read_csv(os.path.join(SH, "shift_metrics_mean_spectrum.csv"))
    rows = []
    for task in ["five_way", "binary"]:
        for sp in ["AS", "LM"]:
            for p in ["S0", "S0p", "S1"]:
                r = M[(M.task == task) & (M.protocol == p) & (M.direction == sp) & (M.scope == "pooled")].iloc[0]
                rows.append({"task": task, "species": sp, "protocol": p, "n": int(r.n), "bacc": r.bacc,
                             "ci_acq": ci_str(r.ci_acq_lo, r.ci_acq_hi), "ci_session": ci_str(r.ci_ses_lo, r.ci_ses_hi),
                             "macro_f1": r.macro_f1})
    S4 = M[(M.protocol == "S4") & (M.task == "five_way")][["direction", "scope", "n", "bacc", "ci_acq_lo", "ci_acq_hi"]]
    write_table(pd.DataFrame(rows), "baseline_results")
    write_table(S4, "forward_temporal_results")

    lad, pair = [], []
    for rep in ["mean_spectrum", "dist_all", "spatial", "dist_all+spatial", "pixsnv_all"]:
        L = rd(f"shift/shift_ladder_{rep}.csv")
        Pp = rd(f"shift/shift_paired_{rep}.csv")
        if L is not None:
            lad.append(L)
        if Pp is not None:
            pair.append(Pp[~Pp.contrast.str.startswith("size_matched")].assign(rep=rep))
            sm = Pp[Pp.contrast.str.startswith("size_matched")].groupby(["rep", "task", "direction"]).agg(
                delta=("delta", "mean"), lo=("lo", "min"), hi=("hi", "max")).reset_index().assign(contrast="size_matched_S2m_to_S3 (mean Δ; CI range over drop choices)")
            pair.append(sm)
    if lad:
        L = pd.concat(lad)
        L["ci_acq"] = [ci_str(a, b) for a, b in zip(L.ci_acq_lo, L.ci_acq_hi)]
        write_table(L[["rep", "task", "direction", "level", "n", "bacc", "ci_acq", "macro_f1"]], "shift_results")
        Pp = pd.concat(pair)
        Pp["ci"] = [ci_str(a, b) for a, b in zip(Pp.lo, Pp.hi)]
        write_table(Pp[["rep", "task", "direction", "contrast", "delta", "ci"]], "shift_paired_contrasts")

    A = rd("representations/representation_ablation.csv")
    Pd = rd("representations/representation_paired_vs_mean.csv")
    if A is not None:
        A = A[A.protocol.isin(["S1", "S2", "S3", "S5"])].copy()
        A["ci_acq"] = [ci_str(a, b) for a, b in zip(A.ci_acq_lo, A.ci_acq_hi)]
        write_table(A[["task", "protocol", "direction", "rep", "n", "bacc", "ci_acq", "macro_f1"]], "representation_results")
    if Pd is not None:
        Pd = Pd.copy(); Pd["ci"] = [ci_str(a, b) for a, b in zip(Pd.delta_lo, Pd.delta_hi)]
        write_table(Pd[["rep", "task", "protocol", "direction", "n", "bacc_base", "bacc_rep", "delta_vs_mean", "ci", "ci_excludes_0"]], "representation_paired_contrasts")
    Sd = rd("representations/species_identity_diagnostic.csv")
    if Sd is not None:
        write_table(Sd, "species_identity_results")
    D6 = rd("deep/learned_models_summary.csv")
    if D6 is not None:
        write_table(D6, "deep_model_results")
    Pm, Pp = rd("potato/potato_metrics.csv"), rd("potato/potato_paired.csv")
    if Pm is not None:
        q = Pm[Pm.scope == "pooled"].copy(); q["ci_plant"] = [ci_str(a, b) for a, b in zip(q.ci_plant_lo, q.ci_plant_hi)]
        write_table(q[["sensor", "task", "protocol", "n", "bacc", "ci_plant", "macro_f1", "chance"]], "external_validation")
        pp = Pp.copy(); pp["ci"] = [ci_str(a, b) for a, b in zip(pp.lo, pp.hi)]
        write_table(pp[["sensor", "task", "contrast", "delta", "ci"]], "external_validation_paired_contrasts")
    ls = []
    for f in sorted(os.listdir(SH)):
        m_ex = re.match(r"shift_metrics_(.+?)__excl_disputed(__S0S1S2S3S5)?\.csv$", f)
        if m_ex:
            rep = m_ex.group(1)
            full = pd.read_csv(os.path.join(SH, f"shift_metrics_{rep}.csv"))
            ex = pd.read_csv(os.path.join(SH, f))
            key = ["task", "protocol", "direction", "scope"]
            m = full.merge(ex, on=key, suffixes=("_full", "_excl"))
            m = m[m.scope.isin(["pooled", "pooled_shared_dates"]) & m.protocol.isin(["S0", "S1", "S2", "S3", "S5"])]
            ls.append(m[key + ["bacc_full", "bacc_excl"]].assign(rep=rep, delta=lambda d: d.bacc_excl - d.bacc_full))
    if ls:
        write_table(pd.concat(ls)[["rep", "task", "protocol", "direction", "bacc_full", "bacc_excl", "delta"]], "sensitivity_results")

    V = [pd.read_csv(os.path.join(SH, f)) for f in sorted(os.listdir(SH)) if f.startswith("source_validity_perm_")]
    if V:
        V = pd.concat(V).reset_index(drop=True)
        V["p_holm_within_rep"] = np.nan
        for rep, g in V.groupby("rep"):
            p = g.p_perm.to_numpy(); o = np.argsort(p); m = len(p)
            adj = np.maximum.accumulate([min(1, (m - i) * p[o[i]]) for i in range(m)])
            V.loc[g.index[o], "p_holm_within_rep"] = adj
        V["transfer_interpretation"] = np.where(V.verdict == "source temporally valid", "interpretable as species-transfer evidence",
                                       np.where(V.verdict.str.startswith("weakly"), "interpretable with caveat (inconsistent across sessions)",
                                                "NOT interpretable as isolated species generalization"))
        V["applies_to_direction"] = V.species + "->" + V.species.map({"AS": "LM", "LM": "AS"})
        write_table(V[["rep", "species", "applies_to_direction", "task", "S1_nested_bacc", "per_session_bacc", "null_mean", "p_perm",
                       "p_holm_within_rep", "n_perm", "verdict", "transfer_interpretation"]], "source_validity")

    VP = rd("variance_partition/variance_partition_terms.csv")
    if VP is not None:
        write_table(VP.drop(columns=["plot_group"]), "spectral_variance_partition")
    ER = rd("error_analysis/per_session_errors.csv")
    if ER is not None:
        write_table(ER, "per_session_errors")
