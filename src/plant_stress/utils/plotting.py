"""Publication-quality plotting helpers used by the exploratory-analysis figures.

All figures are written at 300+ dpi with explicit axis labels and units. A
single style function is applied everywhere so the figure set reads as one
system in a paper.
"""

from __future__ import annotations

import os
from collections.abc import Sequence

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from plant_stress.utils.common import FIGURES, PALETTE, TREATMENT_LABELS

DPI = 300

# Canonical VNIR regions used for annotating wavelength axes. Boundaries are
# conventional rather than exact physical constants.
SPECTRAL_REGIONS = [
    (400, 500, "Blue\n(carotenoid/chl absorption)", "#cfd8ff"),
    (500, 580, "Green\n(reflectance peak)", "#d3f0d3"),
    (580, 680, "Red\n(chlorophyll absorption)", "#ffd5d5"),
    (680, 760, "Red edge", "#ffe8c2"),
    (760, 1004, "NIR plateau\n(leaf/canopy structure)", "#ececec"),
]


def use_paper_style() -> None:
    mpl.rcParams.update(
        {
            "figure.dpi": 110,
            "savefig.dpi": DPI,
            "savefig.bbox": "tight",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.5,
            "legend.frameon": False,
            "legend.fontsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "figure.autolayout": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save(fig, name: str, subdir: str = "") -> str:
    out = os.path.join(FIGURES, subdir)
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, name if name.endswith((".png", ".pdf")) else name + ".png")
    fig.savefig(path, dpi=DPI)
    pdf = os.path.splitext(path)[0] + ".pdf"
    fig.savefig(pdf)
    plt.close(fig)
    return path


def annotate_regions(ax, ymin: float | None = None, ymax: float | None = None,
                     label: bool = True, alpha: float = 0.35) -> None:
    """Shade the canonical VNIR regions behind a wavelength-axis plot."""
    y0, y1 = ax.get_ylim() if ymin is None else (ymin, ymax)
    for lo, hi, name, colour in SPECTRAL_REGIONS:
        ax.axvspan(lo, hi, color=colour, alpha=alpha, lw=0, zorder=0)
        if label:
            ax.text(
                (lo + hi) / 2,
                y1,
                name.split("\n")[0],
                ha="center",
                va="bottom",
                fontsize=6.5,
                color="#444444",
            )
    ax.set_ylim(y0, y1)


def plot_mean_spectra(
    ax,
    wavelengths: np.ndarray,
    X: np.ndarray,
    labels: Sequence[str],
    palette: dict | None = None,
    band: str = "sem",
    label_map: dict | None = None,
    lw: float = 1.6,
) -> None:
    """Mean spectrum per label with a shaded dispersion band.

    ``band='sem'`` draws mean ± standard error, ``'sd'`` mean ± 1 SD, ``None``
    draws means only.
    """
    palette = palette or PALETTE.treatments
    labels = np.asarray(labels)
    for lab in [l for l in palette if l in set(labels.tolist())] or sorted(set(labels.tolist())):
        m = labels == lab
        if m.sum() == 0:
            continue
        mu = X[m].mean(axis=0)
        ax.plot(
            wavelengths,
            mu,
            color=palette.get(lab, None),
            lw=lw,
            label=(label_map or TREATMENT_LABELS).get(lab, lab),
            zorder=3,
        )
        if band and m.sum() > 1:
            sd = X[m].std(axis=0, ddof=1)
            err = sd / np.sqrt(m.sum()) if band == "sem" else sd
            ax.fill_between(
                wavelengths, mu - err, mu + err, color=palette.get(lab, None), alpha=0.18, lw=0, zorder=2
            )
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("ROI mean reflectance (–)")
    ax.set_xlim(wavelengths.min(), wavelengths.max())
