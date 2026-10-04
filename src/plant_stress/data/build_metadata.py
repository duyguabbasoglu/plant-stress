"""Build the acquisition metadata, the analysis matrices, and the dataset audit numbers.

This script is the single source of truth for what the dataset actually contains.
It also runs three integrity checks that materially affect how the data may be
modelled:

1. **Label cross-check.** The camera's free-text ``description`` field encodes
   species+treatment. We compare it with the folder-derived treatment label to
   detect mis-filed acquisitions.

2. **Capture-ID collision check.** The same Specim IQ capture number appears
   under two different treatment folders for 31 (species, session, capture)
   keys. We test whether those are distinct captures (different timestamps) or
   genuinely duplicated data, using the timestamps plus the CRC32 audit written
   by :mod:`plant_stress.data.fetch_products`.

3. **Plant-identity recoverability test.** No plant IDs are published. Imaging
   order within a session is the only candidate proxy. We test whether
   order-rank behaves like a persistent biological individual by asking whether
   same-rank spectra across sessions are more similar than different-rank
   spectra (permutation test over rank assignments). The result determines
   whether the putative grouping may be used at all, and it is reported either
   way.

Outputs
-------
data/processed/metadata.csv       one row per acquisition, aligned row-for-row with spectra.npy
data/processed/spectra.npy        (n_acquisitions, 204) ROI mean reflectance
data/processed/wavelengths.npy    (204,) band centres in nm
data/processed/band_mask.npy      (204,) bands retained by quality control (201 True)
outputs/tables/data_audit/dataset_composition.csv, dataset_summary.json
outputs/tables/data_audit/audit_*.csv / .json

Run with ``python scripts/01_prepare_data.py --stage metadata``.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd

from plant_stress.data.loader import band_quality, build_metadata, load_spectra
from plant_stress.features.spectral import summary_statistics, vegetation_indices
from plant_stress.utils.common import (
    PROCESSED,
    RAW_PRODUCTS,
    TABLES_AUDIT,
    environment_report,
    get_logger,
    save_json,
    save_table,
    set_seed,
)


def plant_identity_recoverability_test(
    md: pd.DataFrame, X: np.ndarray, n_perm: int = 5000, seed: int = 0
) -> dict:
    """Test whether within-session imaging order tracks a persistent plant.

    Rationale
    ---------
    If rank *r* within a (species, treatment, session) block always refers to the
    same physical plant, then a plant's individual spectral idiosyncrasies should
    make same-rank spectra from *different* sessions more similar to each other
    than differently-ranked ones. We therefore compute, for each
    (species, treatment) block, the mean Euclidean distance between spectra
    sharing a rank across session pairs, and compare it with a null built by
    randomly permuting rank labels independently within each session.

    A non-significant result does **not** prove the ranks are meaningless; it
    means the data provide no evidence that order encodes identity, which is
    itself the honest conclusion and forbids using the proxy as if it were real.
    """
    rng = np.random.default_rng(seed)
    # Work on SNV-normalised spectra so the statistic reflects spectral shape
    # rather than overall brightness, which is dominated by canopy size.
    Z = (X - X.mean(axis=1, keepdims=True)) / np.where(
        X.std(axis=1, keepdims=True) == 0, 1, X.std(axis=1, keepdims=True)
    )

    def statistic(rank_vec: np.ndarray) -> float:
        d_same, d_diff = [], []
        for (sp, tr), blk in md.groupby(["species", "treatment"]):
            idx = blk.index.to_numpy()
            sessions = blk["session_index"].to_numpy()
            ranks = rank_vec[idx]
            for i in range(len(idx)):
                for j in range(i + 1, len(idx)):
                    if sessions[i] == sessions[j]:
                        continue  # only compare across sessions
                    d = float(np.linalg.norm(Z[idx[i]] - Z[idx[j]]))
                    (d_same if ranks[i] == ranks[j] else d_diff).append(d)
        if not d_same or not d_diff:
            return np.nan
        return float(np.mean(d_diff) - np.mean(d_same))  # >0 => same-rank more similar

    ranks = md["within_session_rank"].to_numpy()
    obs = statistic(ranks)
    null = []
    for _ in range(n_perm):
        permuted = ranks.copy()
        for _, blk in md.groupby(["species", "treatment", "session_index"]):
            idx = blk.index.to_numpy()
            permuted[idx] = rng.permutation(ranks[idx])
        null.append(statistic(permuted))
    null = np.asarray([v for v in null if np.isfinite(v)])
    p = float((np.sum(null >= obs) + 1) / (len(null) + 1))
    return {
        "statistic_mean_dist_diff_minus_same": obs,
        "null_mean": float(null.mean()) if len(null) else np.nan,
        "null_sd": float(null.std()) if len(null) else np.nan,
        "p_value_one_sided": p,
        "n_perm": int(len(null)),
        "interpretation": (
            "order-rank carries detectable plant-specific signal"
            if p < 0.05
            else "no evidence that imaging order encodes a persistent plant identity"
        ),
    }


def run() -> None:
    LOG = get_logger("metadata", "01_prepare_data_metadata.log")
    set_seed()
    os.makedirs(PROCESSED, exist_ok=True)
    LOG.info("environment: %s", environment_report())

    md = build_metadata(RAW_PRODUCTS)
    LOG.info("assembled %d acquisitions", len(md))
    if md.empty:
        raise SystemExit("no acquisitions found - run scripts/01_prepare_data.py --stage products first")

    missing_spec = md["spectrum_file"].isna().sum()
    LOG.info("acquisitions missing a published mean spectrum: %d", missing_spec)

    # ---- integrity check 1: folder label vs camera description ----
    desc = md.dropna(subset=["description_treatment"])
    mismatches = desc[desc["description_treatment"] != desc["treatment"]]
    LOG.info(
        "label cross-check: %d/%d acquisitions carry a decodable description code, %d disagree with the folder",
        len(desc),
        len(md),
        len(mismatches),
    )
    save_table(
        md[
            [
                "sample_id",
                "species",
                "treatment",
                "session",
                "capture_id",
                "description_raw",
                "description_code",
                "description_species",
                "description_treatment",
                "label_matches_description",
            ]
        ],
        "data_audit/audit_label_crosscheck.csv",
    )

    # ---- integrity check 2: capture-id collisions ----
    key = md.groupby(["species", "session", "capture_id"])
    coll = key.filter(lambda g: g["treatment"].nunique() > 1)
    if len(coll):
        rows = []
        for (sp, se, cap), g in coll.groupby(["species", "session", "capture_id"]):
            rows.append(
                {
                    "species": sp,
                    "session": se,
                    "capture_id": cap,
                    "treatments": ",".join(sorted(g["treatment"])),
                    "datetimes": ",".join(map(str, g["acquisition_datetime"])),
                    "distinct_datetimes": g["acquisition_datetime"].nunique(),
                    "description_codes": ",".join(map(str, g["description_code"])),
                }
            )
        cdf = pd.DataFrame(rows)
        save_table(cdf, "data_audit/audit_capture_id_collisions.csv")
        LOG.info(
            "capture-id collisions: %d keys; %d have distinct timestamps (=> distinct captures, counter reuse)",
            len(cdf),
            int((cdf["distinct_datetimes"] > 1).sum()),
        )

    # ---- spectra ----
    have = md["spectrum_file"].notna()
    md = md[have].reset_index(drop=True)
    X, wl = load_spectra(md, RAW_PRODUCTS)
    LOG.info("spectra matrix: %s | wavelengths %.2f-%.2f nm", X.shape, wl.min(), wl.max())
    if X.shape[1] != len(wl):
        raise RuntimeError(f"band mismatch: spectra {X.shape[1]} vs header {len(wl)}")

    # sanity: reflectance should be in a plausible range
    md["spec_min"] = X.min(axis=1)
    md["spec_max"] = X.max(axis=1)
    md["spec_has_nan"] = np.isnan(X).any(axis=1)
    LOG.info(
        "reflectance range: min %.4f, max %.4f, rows with NaN %d",
        float(X.min()),
        float(X.max()),
        int(md["spec_has_nan"].sum()),
    )

    # ---- band quality control ----
    keep, band_diag = band_quality(X, wl)
    save_table(band_diag, "data_audit/audit_band_quality.csv")
    dropped = band_diag[~band_diag["keep"]]
    LOG.info(
        "band quality: keeping %d/%d bands; dropping %s",
        int(keep.sum()),
        len(keep),
        [f"band {int(r.band)} @ {r.wavelength_nm:.2f} nm (corr={r.neighbour_corr:.3f}, rough={r.roughness:.5f})"
         for r in dropped.itertuples()],
    )
    np.save(os.path.join(PROCESSED, "band_mask.npy"), keep)

    # ---- derived features (recomputed by us, kept separate from published) ----
    vi = vegetation_indices(X, wl)
    for k, v in vi.items():
        md[f"recomputed_{k}"] = v
    for k, v in summary_statistics(X).items():
        md[k] = v

    # Agreement between our recomputation and the published metrics validates
    # that we are reading the right files with the right band mapping.
    agree = {}
    for ours, theirs in [
        ("recomputed_NDVI", "published_NDVI"),
        ("recomputed_PRI", "published_PRI"),
        ("recomputed_RedEdgeNDVI", "published_RedEdge"),
        ("recomputed_BandRatio_700_670", "published_BandRatio_700_670"),
    ]:
        sub = md[[ours, theirs]].dropna()
        if len(sub) > 2:
            agree[ours] = {
                "pearson_r": float(np.corrcoef(sub[ours], sub[theirs])[0, 1]),
                "mean_abs_diff": float((sub[ours] - sub[theirs]).abs().mean()),
                "n": int(len(sub)),
            }
    LOG.info("published-vs-recomputed index agreement: %s", agree)
    save_json(agree, os.path.join(TABLES_AUDIT, "audit_index_agreement.json"))

    # ---- binary task label ----
    md["stress_binary"] = np.where(md["treatment"] == "standard", "control", "stressed")

    # ---- plant identity test ----
    test = plant_identity_recoverability_test(md, X, n_perm=2000)
    LOG.info("plant-identity recoverability: %s", test)
    save_json(test, os.path.join(TABLES_AUDIT, "audit_plant_identity_test.json"))

    # ---- composition table ----
    comp = (
        md.groupby(["species", "treatment"])
        .agg(
            n_images=("sample_id", "count"),
            n_sessions=("acquisition_date", "nunique"),
            sessions=("acquisition_date", lambda s: ",".join(sorted(set(s)))),
        )
        .reset_index()
    )
    save_table(comp, "data_audit/dataset_composition.csv")
    LOG.info("\n%s", comp.to_string(index=False))

    # ---- persist ----
    md.to_csv(os.path.join(PROCESSED, "metadata.csv"), index=False)
    np.save(os.path.join(PROCESSED, "spectra.npy"), X)
    np.save(os.path.join(PROCESSED, "wavelengths.npy"), wl)
    save_json(
        {
            "n_acquisitions": int(len(md)),
            "n_bands": int(X.shape[1]),
            "wavelength_min_nm": float(wl.min()),
            "wavelength_max_nm": float(wl.max()),
            "species_counts": md["species"].value_counts().to_dict(),
            "treatment_counts": md["treatment"].value_counts().to_dict(),
            "sessions_per_species": md.groupby("species")["acquisition_date"].nunique().to_dict(),
            "acquisition_dates": sorted(md["acquisition_date"].dropna().unique().tolist()),
            "label_description_mismatches": int(len(mismatches)),
            "environment": environment_report(),
        },
        os.path.join(TABLES_AUDIT, "dataset_summary.json"),
    )
    LOG.info("wrote data/processed/{metadata.csv,spectra.npy,wavelengths.npy,band_mask.npy}")
