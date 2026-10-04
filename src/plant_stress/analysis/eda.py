"""Exploratory spectral analysis (supplementary figures S5–S7).

Produces the descriptive evidence a reader needs before any classifier result:
what the spectra look like per species and treatment, how large the
species-versus-treatment contrast is, and whether an unsupervised embedding
organises the data by species, stress or session.

Run with ``python scripts/02_explore_data.py --stage eda``.
"""

from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from plant_stress.data.loader import load_dataset  # noqa: E402
from plant_stress.features.preprocessing import SNV  # noqa: E402
from plant_stress.utils.common import (  # noqa: E402
    PALETTE,
    SPECIES_LABELS,
    SPECIES_SHORT,
    TABLES_EDA,
    TREATMENT_LABELS,
    get_logger,
    save_json,
    save_table,
    set_seed,
)
from plant_stress.utils.plotting import annotate_regions, plot_mean_spectra, save, use_paper_style  # noqa: E402

LOG = get_logger("eda")


def fig1_design(md: pd.DataFrame) -> str:
    """Figure 1 - experimental design and acquisition timeline."""
    fig = plt.figure(figsize=(10.5, 4.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.28)

    # (a) acquisition timeline: one marker per acquisition
    ax = fig.add_subplot(gs[0, 0])
    md = md.copy()
    md["date"] = pd.to_datetime(md["acquisition_date"])
    treatments = list(PALETTE.treatments)
    yticks, ylabels = [], []
    row = 0
    for sp in ["annual_sowthistle", "little_mallow"]:
        for tr in treatments:
            sub = md[(md.species == sp) & (md.treatment == tr)]
            if sub.empty:
                continue
            counts = sub.groupby("date").size()
            ax.scatter(
                counts.index, [row] * len(counts), s=counts.values * 16,
                color=PALETTE.treatments[tr], edgecolor="white", linewidth=0.6, zorder=3,
            )
            yticks.append(row)
            ylabels.append(f"{SPECIES_SHORT[sp]} · {TREATMENT_LABELS[tr]}")
            row += 1
        row += 0.6
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Acquisition date (2025)")
    ax.set_title("(a) Acquisition sessions — marker area ∝ images", loc="left")
    fig.autofmt_xdate(rotation=30)

    # (b) composition
    ax2 = fig.add_subplot(gs[0, 1])
    comp = md.groupby(["species", "treatment"]).size().unstack(fill_value=0)[treatments]
    bottom = np.zeros(len(comp))
    for tr in treatments:
        ax2.bar(
            [SPECIES_SHORT[s] for s in comp.index], comp[tr], bottom=bottom,
            color=PALETTE.treatments[tr], label=TREATMENT_LABELS[tr], width=0.55,
        )
        bottom += comp[tr].values
    for i, (sp, tot) in enumerate(zip(comp.index, bottom)):
        n_sess = md[md.species == sp]["acquisition_date"].nunique()
        ax2.text(i, tot + 2, f"{int(tot)} images\n6 plants × 5 treat. × {n_sess} sessions",
                 ha="center", fontsize=7)
    ax2.set_ylabel("Number of acquisitions")
    ax2.set_ylim(0, bottom.max() * 1.28)
    ax2.set_title("(b) Dataset composition", loc="left")
    ax2.legend(fontsize=6.5, ncol=1, loc="upper center", bbox_to_anchor=(0.5, -0.08))
    return save(fig, "figS5_eda_design_overview", subdir="supplement")


def fig2_spectra(md: pd.DataFrame, X: np.ndarray, wl: np.ndarray) -> str:
    """Figure 2 - mean reflectance by species and treatment, plus difference spectra."""
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.6))

    # top-left: species contrast
    ax = axes[0, 0]
    plot_mean_spectra(ax, wl, X, md["species"].to_numpy(), palette=PALETTE.species,
                      label_map=SPECIES_LABELS)
    annotate_regions(ax)
    ax.set_title("(a) Species mean spectra (± SEM)", loc="left")
    ax.legend(fontsize=6.5)

    # per-species treatment spectra
    for k, sp in enumerate(["annual_sowthistle", "little_mallow"]):
        ax = axes[0, k + 1]
        m = (md.species == sp).to_numpy()
        plot_mean_spectra(ax, wl, X[m], md.loc[m, "treatment"].to_numpy())
        annotate_regions(ax)
        ax.set_title(f"({'bc'[k]}) {SPECIES_LABELS[sp].split(' (')[0]}", loc="left")
        if k == 0:
            ax.legend(fontsize=6.5)

    # difference spectra vs control, per species
    for k, sp in enumerate(["annual_sowthistle", "little_mallow"]):
        ax = axes[1, k]
        m = (md.species == sp).to_numpy()
        ctrl = X[m & (md.treatment == "standard").to_numpy()].mean(axis=0)
        for tr in PALETTE.treatments:
            if tr == "standard":
                continue
            sel = m & (md.treatment == tr).to_numpy()
            if sel.sum() == 0:
                continue
            ax.plot(wl, X[sel].mean(axis=0) - ctrl, color=PALETTE.treatments[tr],
                    lw=1.5, label=TREATMENT_LABELS[tr])
        ax.axhline(0, color="#444444", lw=0.8, ls="--")
        annotate_regions(ax, label=False)
        ax.set_xlabel("Wavelength (nm)")
        ax.set_ylabel("Δ reflectance vs control (–)")
        ax.set_title(f"({'de'[k]}) Difference from control — {SPECIES_SHORT[sp]}", loc="left")
        if k == 0:
            ax.legend(fontsize=6.5)

    # within-group dispersion
    ax = axes[1, 2]
    for sp in ["annual_sowthistle", "little_mallow"]:
        m = (md.species == sp).to_numpy()
        sd = np.vstack([X[m & (md.treatment == t).to_numpy()].std(axis=0)
                        for t in PALETTE.treatments if (m & (md.treatment == t).to_numpy()).sum() > 1]).mean(axis=0)
        ax.plot(wl, sd, color=PALETTE.species[sp], lw=1.6, label=SPECIES_SHORT[sp])
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Within-treatment SD (–)")
    ax.set_title("(f) Biological + measurement dispersion", loc="left")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return save(fig, "figS6_eda_mean_spectra", subdir="supplement")


def fig3_embedding(md: pd.DataFrame, X: np.ndarray) -> tuple[str, dict]:
    """Figure 3 - PCA (and UMAP if available) coloured by species, stress, session."""
    Z = StandardScaler().fit_transform(SNV().fit_transform(X))
    pca = PCA(n_components=10, random_state=0).fit(Z)
    P = pca.transform(Z)
    ev = pca.explained_variance_ratio_

    embeds = [("PCA", P[:, :2], f"PC1 ({ev[0]*100:.1f}%)", f"PC2 ({ev[1]*100:.1f}%)")]
    try:
        import umap

        U = umap.UMAP(n_neighbors=15, min_dist=0.1, random_state=0).fit_transform(Z)
        embeds.append(("UMAP", U, "UMAP-1", "UMAP-2"))
    except (ImportError, ValueError, RuntimeError) as exc:  # pragma: no cover
        # UMAP is an optional embedding for the supplement; PCA carries the figure without it.
        LOG.warning("UMAP unavailable (%s); PCA only", exc)

    fig, axes = plt.subplots(len(embeds), 3, figsize=(12.2, 4.0 * len(embeds)), squeeze=False)
    sess_codes = pd.factorize(md["species"] + "_S" + md["session_index"].astype(str))[0]
    for r, (nm, E, xl, yl) in enumerate(embeds):
        ax = axes[r][0]
        for sp, c in PALETTE.species.items():
            m = (md.species == sp).to_numpy()
            ax.scatter(E[m, 0], E[m, 1], s=22, color=c, alpha=0.85, edgecolor="white",
                       linewidth=0.4, label=SPECIES_LABELS[sp].split(" (")[0])
        ax.set_title(f"({'ad'[r]}) {nm} — coloured by species", loc="left")
        ax.legend(fontsize=6.5)
        ax = axes[r][1]
        for tr, c in PALETTE.treatments.items():
            m = (md.treatment == tr).to_numpy()
            ax.scatter(E[m, 0], E[m, 1], s=22, color=c, alpha=0.85, edgecolor="white",
                       linewidth=0.4, label=TREATMENT_LABELS[tr])
        ax.set_title(f"({'be'[r]}) {nm} — coloured by treatment", loc="left")
        ax.legend(fontsize=6)
        ax = axes[r][2]
        sc = ax.scatter(E[:, 0], E[:, 1], s=22, c=sess_codes, cmap="viridis", alpha=0.85,
                        edgecolor="white", linewidth=0.4)
        ax.set_title(f"({'cf'[r]}) {nm} — coloured by session", loc="left")
        plt.colorbar(sc, ax=ax, label="session (species-nested)")
        for c in range(3):
            axes[r][c].set_xlabel(xl)
            axes[r][c].set_ylabel(yl)
    fig.tight_layout()
    path = save(fig, "figS7_eda_embedding", subdir="supplement")

    # How much of the leading variance is species versus treatment?
    from sklearn.metrics import silhouette_score

    stats = {
        "explained_variance_ratio_pc1_10": ev.tolist(),
        "silhouette_species_pca10": float(silhouette_score(P, md["species"])),
        "silhouette_treatment_pca10": float(silhouette_score(P, md["treatment"])),
        "silhouette_session_pca10": float(silhouette_score(P, md["species"] + md["session_index"].astype(str))),
    }
    for sp in ["annual_sowthistle", "little_mallow"]:
        m = (md.species == sp).to_numpy()
        stats[f"silhouette_treatment_within_{sp}"] = float(silhouette_score(P[m], md.loc[m, "treatment"]))
    return path, stats


def nir_treatment_differences(md: pd.DataFrame, X: np.ndarray, wl: np.ndarray) -> pd.DataFrame:
    """Treatment-minus-control mean ROI reflectance averaged over 760-1000 nm.

    Raw reflectance (201 QC bands), pooled over sessions and per session, per species.
    Descriptive only: NIR level on a handheld camera also reflects canopy size, leaf
    angle and camera distance, so a sign difference is not a physiological mechanism.
    """
    nir = (wl >= 760) & (wl <= 1000)
    date = md.session_date.astype(str).to_numpy()
    rows = []
    for sp in ["annual_sowthistle", "little_mallow"]:
        m_sp = (md.species == sp).to_numpy()
        scopes = [("pooled", m_sp)] + [(f"session={d}", m_sp & (date == d)) for d in sorted(set(date[m_sp]))]
        for scope, sel in scopes:
            ctrl = X[sel & (md.treatment == "standard").to_numpy()][:, nir].mean()
            for tr in ["drought", "overwater", "highfert", "lowfert"]:
                v = float(X[sel & (md.treatment == tr).to_numpy()][:, nir].mean() - ctrl)
                rows.append({"species": SPECIES_SHORT[sp], "scope": scope, "treatment": tr,
                             "delta_nir_reflectance_vs_control": v, "sign": int(np.sign(v))})
    out = pd.DataFrame(rows)
    pooled = out[out.scope == "pooled"].pivot(index="treatment", columns="species", values="sign")
    out["same_sign_both_species_pooled"] = out.treatment.map((pooled["AS"] == pooled["LM"]).to_dict())
    sess = out[out.scope != "pooled"].groupby(["species", "treatment"]).sign.agg(lambda s: max((s > 0).mean(), (s < 0).mean()))
    out["session_sign_consistency"] = [sess.get((s, t), np.nan) for s, t in zip(out.species, out.treatment)]
    return out


def run() -> None:
    set_seed()
    use_paper_style()
    md, X, wl = load_dataset()
    LOG.info("loaded %d acquisitions x %d bands", *X.shape)

    p1 = fig1_design(md)
    p2 = fig2_spectra(md, X, wl)
    p3, stats = fig3_embedding(md, X)
    LOG.info("embedding statistics: %s", stats)
    save_json(stats, os.path.join(TABLES_EDA, "eda_embedding_stats.json"))

    # Table: per-treatment index summaries actually used in the paper text.
    cols = [c for c in md.columns if c.startswith(("recomputed_", "published_"))]
    tbl = md.groupby(["species", "treatment"])[cols + ["mean_reflectance", "std_reflectance"]].agg(["mean", "std"])
    tbl.columns = ["__".join(c) for c in tbl.columns]
    save_table(tbl.reset_index(), "eda/eda_index_summary.csv")
    save_table(nir_treatment_differences(md, X, wl), "eda/nir_treatment_differences.csv")

    LOG.info("figures: %s | %s | %s", p1, p2, p3)
