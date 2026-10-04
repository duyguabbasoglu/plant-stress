"""Spectral variance partition by session, treatment, species and plant identity.

Question: is acquisition-session structure in the spectra quantitatively comparable to,
or larger than, treatment structure? Descriptive and non-causal: "session" bundles
illumination, calibration, handling and developmental change between imaging dates.

Method
------
Balanced designs allow an exact orthogonal decomposition of the total (Euclidean) sum
of squares of the spectra into factor terms. The multivariate Euclidean SS is the sum
of the per-band univariate SS, so each ``ss_fraction`` is the share of total spectral
variance attributable to a term (the R^2 of a distance-based PERMANOVA with Euclidean
distance). Pseudo-F statistics use the design-appropriate error term; p-values come from
restricted permutations that respect the design.

Input: per-spectrum SNV (as in the classifiers), then each band z-scored across the
analysed acquisitions so that every wavelength contributes equally (``snv_bandz``,
primary). Sensitivity: SNV without band scaling (``snv``). Per-band fractions do not
depend on band scaling.

Designs
-------
weeds, per species   session x treatment, 6 acquisitions per cell (balanced two-way).
                     Plant identity is unknown and stays in the residual. Permutations:
                     session labels within treatment; treatment labels within session.
                     They ignore the unidentified repeated plants, so p-values are
                     approximate.
weeds, shared dates  species x date x treatment on the two shared dates (balanced
                     three-way); descriptive only.
potato (VNIR)        split-plot with TRUE plant IDs: treatment (water x nematode, between
                     plants), plant within treatment, session (within plants),
                     session x treatment, residual. Permutations: session within plant;
                     water among plants within nematode cell (F against plant within
                     treatment); plant labels within treatment x session cells.

Outputs (outputs/tables/variance_partition/)
  variance_partition_terms.csv     one row per dataset x scope x input x term
  variance_partition_per_band.csv  per-wavelength ss_fraction of the main terms (snv input)
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import SHARED_DATES
from plant_stress.utils.common import POTATO_RAW, SEED, TABLES_VARIANCE

N_PERM = 999


# --------------------------------------------------------------------------
# Sums of squares
# --------------------------------------------------------------------------
def snv(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    sd = X.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (X - X.mean(axis=1, keepdims=True)) / sd


def band_z(Y: np.ndarray) -> np.ndarray:
    sd = Y.std(axis=0, keepdims=True)
    sd[sd == 0] = 1.0
    return (Y - Y.mean(axis=0, keepdims=True)) / sd


def joint_codes(*factors) -> np.ndarray:
    """Integer code (0..k-1) of the joint level of one or more factors."""
    code = np.zeros(len(factors[0]), dtype=np.int64)
    for f in factors:
        _, inv = np.unique(np.asarray(f), return_inverse=True)
        code = code * (int(inv.max()) + 1) + inv
    return np.unique(code, return_inverse=True)[1]


def ss_between(Y: np.ndarray, codes: np.ndarray) -> np.ndarray:
    """Per-band between-group sum of squares: sum_g n_g (mean_g - grand mean)^2."""
    k = int(codes.max()) + 1
    G = np.zeros((len(codes), k))
    G[np.arange(len(codes)), codes] = 1.0
    n_g = G.sum(0)
    means = (G.T @ Y) / n_g[:, None]
    return (n_g[:, None] * (means - Y.mean(0)) ** 2).sum(0)


def ss_total(Y: np.ndarray) -> np.ndarray:
    return ((Y - Y.mean(0)) ** 2).sum(0)


def is_balanced(*factors) -> bool:
    return len(np.unique(np.bincount(joint_codes(*factors)))) == 1


def two_way(Y, a, b) -> dict:
    """Balanced two-way factorial decomposition (per-band arrays)."""
    assert is_balanced(a, b), "two-way decomposition requires a balanced design"
    A, B = ss_between(Y, joint_codes(a)), ss_between(Y, joint_codes(b))
    cells = ss_between(Y, joint_codes(a, b))
    return {"A": A, "B": B, "AxB": cells - A - B, "residual": ss_total(Y) - cells}


def three_way(Y, a, b, c) -> dict:
    """Balanced three-way factorial decomposition (per-band arrays)."""
    assert is_balanced(a, b, c), "three-way decomposition requires a balanced design"
    ssb = lambda *f: ss_between(Y, joint_codes(*f))  # noqa: E731
    A, B, C = ssb(a), ssb(b), ssb(c)
    AB, AC, BC = ssb(a, b) - A - B, ssb(a, c) - A - C, ssb(b, c) - B - C
    cells = ssb(a, b, c)
    return {"A": A, "B": B, "C": C, "AxB": AB, "AxC": AC, "BxC": BC, "AxBxC": cells - A - B - C - AB - AC - BC,
            "residual": ss_total(Y) - cells}


def split_plot(Y, plant, session, water, nematode) -> dict:
    """Split-plot decomposition: treatment and plant-within-treatment between plants;
    session and session x treatment within plants (one observation per plant x session)."""
    trt = joint_codes(water, nematode)
    assert is_balanced(trt, session) and is_balanced(plant, session), "split-plot requires a balanced design"
    T = ss_between(Y, trt)
    W, N = ss_between(Y, joint_codes(water)), ss_between(Y, joint_codes(nematode))
    P = ss_between(Y, joint_codes(plant))
    S = ss_between(Y, joint_codes(session))
    TS = ss_between(Y, joint_codes(trt, session)) - T - S
    WS = ss_between(Y, joint_codes(water, session)) - W - S
    return {"water": W, "nematode": N, "water x nematode": T - W - N, "treatment": T,
            "plant within treatment": P - T, "session": S, "session x treatment": TS, "session x water": WS,
            "residual": ss_total(Y) - P - S - TS}


def permute_within(labels, blocks, rng) -> np.ndarray:
    """Permute ``labels`` independently inside each block."""
    out = np.asarray(labels).copy()
    blocks = np.asarray(blocks)
    for b in np.unique(blocks):
        idx = np.flatnonzero(blocks == b)
        out[idx] = rng.permutation(out[idx])
    return out


def _pseudo_f(ss: dict, df: dict, term: str, error: str) -> float:
    return float((ss[term] / df[term]) / (ss[error] / df[error]))


def _p(null: list[float], obs: float) -> float:
    null = np.asarray(null)
    return float((1 + (null >= obs).sum()) / (1 + len(null)))


# --------------------------------------------------------------------------
# Datasets
# --------------------------------------------------------------------------
def _weeds_species(md, X, wl, n_perm, rows, band_rows):
    for k, sp in enumerate(("annual_sowthistle", "little_mallow")):
        m = (md.species == sp).to_numpy()
        sess = md.session_date.astype(str).to_numpy()[m]
        trt = md.treatment.to_numpy()[m]
        Z = snv(X[m])
        ls, lt, n = len(np.unique(sess)), len(np.unique(trt)), int(m.sum())
        df = {"session": ls - 1, "treatment": lt - 1, "session x treatment": (ls - 1) * (lt - 1), "residual": n - ls * lt}

        def terms(Y, s_lab, t_lab):
            d = two_way(Y, s_lab, t_lab)
            return {"session": d["A"], "treatment": d["B"], "session x treatment": d["AxB"], "residual": d["residual"]}

        for inp, Y in (("snv_bandz", band_z(Z)), ("snv", Z)):
            per_band = terms(Y, sess, trt)
            ss = {t: float(v.sum()) for t, v in per_band.items()}
            tot = sum(ss.values())
            rng_s = np.random.default_rng([SEED, k, 1])
            rng_t = np.random.default_rng([SEED, k, 2])
            null_s, null_t = [], []
            for _ in range(n_perm):
                sp_ = {t: v.sum() for t, v in terms(Y, permute_within(sess, trt, rng_s), trt).items()}
                null_s.append(_pseudo_f(sp_, df, "session", "residual"))
                tp_ = {t: v.sum() for t, v in terms(Y, sess, permute_within(trt, sess, rng_t)).items()}
                null_t.append(_pseudo_f(tp_, df, "treatment", "residual"))
            p = {"session": (_p(null_s, _pseudo_f(ss, df, "session", "residual")), "session labels within treatment"),
                 "treatment": (_p(null_t, _pseudo_f(ss, df, "treatment", "residual")), "treatment labels within session")}
            for t in ("session", "treatment", "session x treatment", "residual"):
                rows.append({"dataset": "weeds", "scope": sp, "input": inp, "term": t, "partition": "main",
                             "plot_group": "residual" if t == "residual" else t, "df": df[t], "ss": ss[t],
                             "ss_fraction": ss[t] / tot,
                             "pseudo_F": np.nan if t == "residual" else _pseudo_f(ss, df, t, "residual"),
                             "F_error_term": "" if t == "residual" else "residual (incl. unidentified plant)",
                             "p_perm": p.get(t, (np.nan, ""))[0], "n_perm": n_perm if t in p else 0,
                             "permutation_scheme": p.get(t, (np.nan, ""))[1], "n_obs": n, "n_bands": Y.shape[1]})
            if inp == "snv":
                tot_b = sum(per_band.values())
                for t in ("session", "treatment", "session x treatment"):
                    band_rows += [{"dataset": "weeds", "scope": sp, "term": t, "wavelength_nm": float(w), "ss_fraction": float(f)}
                                  for w, f in zip(wl, per_band[t] / tot_b)]


def _weeds_shared_dates(md, X, rows):
    m = md.session_date.astype(str).isin(SHARED_DATES).to_numpy()
    sp, date, trt = md.species.to_numpy()[m], md.session_date.astype(str).to_numpy()[m], md.treatment.to_numpy()[m]
    Z = snv(X[m])
    n = int(m.sum())
    names = {"A": "species", "B": "date", "C": "treatment", "AxB": "species x date", "AxC": "species x treatment",
             "BxC": "date x treatment", "AxBxC": "species x date x treatment", "residual": "residual"}
    df = {"A": 1, "B": 1, "C": 4, "AxB": 1, "AxC": 4, "BxC": 4, "AxBxC": 4, "residual": n - 20}
    for inp, Y in (("snv_bandz", band_z(Z)), ("snv", Z)):
        d = three_way(Y, sp, date, trt)
        ss = {t: float(v.sum()) for t, v in d.items()}
        tot = sum(ss.values())
        for t in d:
            rows.append({"dataset": "weeds", "scope": "shared_dates_both_species", "input": inp, "term": names[t],
                         "partition": "main", "plot_group": names[t] if t in ("A", "B", "C", "residual") else "interactions",
                         "df": df[t], "ss": ss[t], "ss_fraction": ss[t] / tot,
                         "pseudo_F": np.nan if t == "residual" else _pseudo_f(ss, df, t, "residual"),
                         "F_error_term": "" if t == "residual" else "residual", "p_perm": np.nan, "n_perm": 0,
                         "permutation_scheme": "", "n_obs": n, "n_bands": Y.shape[1]})


def _potato(n_perm, rows, band_rows):
    from plant_stress.data.potato import load_potato

    md, Z, bands, _ = load_potato("vnir")  # one SNV-normalised plant-mean signature per plant x session
    plant, sess, water = md.plant_id.to_numpy(), md.session.to_numpy(), md.Watering.to_numpy()
    nem = (md.Nematode.astype(str) + "|" + md.Inoculum.astype(str)).to_numpy()
    n = len(md)
    df = {"water": 1, "nematode": 4, "water x nematode": 4, "treatment": 9, "plant within treatment": 60, "session": 2,
          "session x treatment": 18, "session x water": 2, "residual": 120}
    assert n == 210 and len(np.unique(plant)) == 70
    pl = md.drop_duplicates("plant_id")
    pl_ids, pl_water, pl_nem = pl.plant_id.to_numpy(), pl.Watering.to_numpy(), (pl.Nematode.astype(str) + "|" + pl.Inoculum.astype(str)).to_numpy()
    trt_sess = joint_codes(water, nem, sess)
    groups = {"water": "water", "nematode": "nematode (+ water x nematode)", "water x nematode": "nematode (+ water x nematode)",
              "plant within treatment": "plant within treatment", "session": "session",
              "session x treatment": "session x treatment", "residual": "residual"}
    for inp, Y in (("snv_bandz", band_z(Z)), ("snv", Z)):
        per_band = split_plot(Y, plant, sess, water, nem)
        ss = {t: float(v.sum()) for t, v in per_band.items()}
        tot = float(ss_total(Y).sum())
        obs = {"session": _pseudo_f(ss, df, "session", "residual"),
               "water": _pseudo_f(ss, df, "water", "plant within treatment"),
               "plant within treatment": _pseudo_f(ss, df, "plant within treatment", "residual")}
        rng = {t: np.random.default_rng([SEED, 7, i]) for i, t in enumerate(obs)}
        null = {t: [] for t in obs}
        for _ in range(n_perm):
            s_perm = permute_within(sess, plant, rng["session"])
            null["session"].append(_pseudo_f({t: v.sum() for t, v in split_plot(Y, plant, s_perm, water, nem).items()},
                                             df, "session", "residual"))
            w_map = dict(zip(pl_ids, permute_within(pl_water, pl_nem, rng["water"])))
            w_perm = np.array([w_map[p] for p in plant])
            null["water"].append(_pseudo_f({t: v.sum() for t, v in split_plot(Y, plant, sess, w_perm, nem).items()},
                                           df, "water", "plant within treatment"))
            p_perm = permute_within(plant, trt_sess, rng["plant within treatment"])
            null["plant within treatment"].append(_pseudo_f({t: v.sum() for t, v in split_plot(Y, p_perm, sess, water, nem).items()},
                                                            df, "plant within treatment", "residual"))
        schemes = {"session": "session labels within plant", "water": "water labels among plants within nematode cell",
                   "plant within treatment": "plant labels within treatment x session cell"}
        errors = {"water": "plant within treatment", "nematode": "plant within treatment", "water x nematode": "plant within treatment",
                  "treatment": "plant within treatment", "plant within treatment": "residual", "session": "residual",
                  "session x treatment": "residual", "session x water": "residual"}
        for t in ("water", "nematode", "water x nematode", "plant within treatment", "session", "session x treatment",
                  "residual", "treatment", "session x water"):
            main = t in groups
            rows.append({"dataset": "potato", "scope": "all_plants", "input": inp, "term": t,
                         "partition": "main" if main else "detail", "plot_group": groups.get(t, ""), "df": df[t], "ss": ss[t],
                         "ss_fraction": ss[t] / tot,
                         "pseudo_F": np.nan if t == "residual" else _pseudo_f(ss, df, t, errors[t]),
                         "F_error_term": errors.get(t, ""),
                         "p_perm": _p(null[t], obs[t]) if t in obs else np.nan, "n_perm": n_perm if t in obs else 0,
                         "permutation_scheme": schemes.get(t, ""), "n_obs": n, "n_bands": Y.shape[1]})
        if inp == "snv":
            tot_b = ss_total(Y)
            for t in ("session", "water", "plant within treatment", "session x water"):
                band_rows += [{"dataset": "potato", "scope": "all_plants", "term": t, "wavelength_nm": float(w), "ss_fraction": float(f)}
                              for w, f in zip(bands[:Y.shape[1]], per_band[t] / tot_b)]


def run(n_perm: int = N_PERM) -> None:
    os.makedirs(TABLES_VARIANCE, exist_ok=True)
    md, X, wl = load_dataset()
    rows, band_rows = [], []
    _weeds_species(md, X, wl, n_perm, rows, band_rows)
    _weeds_shared_dates(md, X, rows)
    if os.path.exists(os.path.join(POTATO_RAW, "measurements.xlsx")):
        _potato(n_perm, rows, band_rows)
    else:
        print("potato raw data not found; run scripts/06_run_external_validation.py --stage fetch for the potato partition")
    V = pd.DataFrame(rows)
    V.to_csv(os.path.join(TABLES_VARIANCE, "variance_partition_terms.csv"), index=False)
    pd.DataFrame(band_rows).to_csv(os.path.join(TABLES_VARIANCE, "variance_partition_per_band.csv"), index=False)
    pd.set_option("display.width", 220)
    print(V[V.input == "snv_bandz"][["dataset", "scope", "term", "df", "ss_fraction", "pseudo_F", "p_perm"]].round(4).to_string(index=False))
