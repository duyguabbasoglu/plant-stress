"""Acquisition-level representations from compact ROI pixel records.

Every feature is a deterministic function of ONE acquisition's own pixels
(row-wise), so building the matrices for all 240 acquisitions up front cannot
leak information across splits. Everything fitted (scaling, PCA, selection,
classifier) happens later, inside the training fold (src/plant_stress/evaluation/protocols.py).

Feature blocks (data/processed/features/<name>.npz with X, sample_id, feature_names)
-----------------------------------------------------------------------------
dist_mean        per-band ROI mean (201)          == published mean spectrum
dist_meanstd     mean + std per band (402)
dist_quantile    median, p10, p25, p75, p90, IQR per band (1206)
dist_all         mean, median, std, IQR, p10, p25, p75, p90 per band (1608)
index_dist       8 distribution stats of 5 fixed index maps (40)
                 NDVI(800,670), PRI(531,570), RedEdgeNDVI(800,720),
                 WBI = R900/R970 (pre-registered), NDWI970 = ND(860,970)
morph            13 plant-mask morphology descriptors
texture          6 fixed maps x 6 texture statistics (36)
spatial          morph + texture (49)
probe_wbi        [WBI mean-spectrum, WBI ROI median] (2)   Phase 7
probe_wbi_ndwi   probe_wbi + NDWI970 (mean-spectrum, ROI median) (4)

Band choice uses nearest retained QC band to the nominal wavelength (verified in
docs/preregistration/water_probe.md). Texture quantisation is per image
(2nd-98th percentile of the map within the ROI -> 16 levels); GLCM pairs are
counted only when BOTH pixels lie inside the ROI.

Caveat recorded for the paper: the Specim IQ is handheld, so pixel-unit
morphology conflates plant size with camera-to-plant distance.
"""

from __future__ import annotations

import glob
import os

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import ConvexHull, QhullError

from plant_stress.data.loader import load_dataset
from plant_stress.utils.common import FEATURES, ROI_PIXELS

COMPACT = ROI_PIXELS
FEAT = FEATURES
STAT_NAMES = ["mean", "median", "std", "iqr", "p10", "p25", "p75", "p90"]


def safe(s: str) -> str:
    return s.replace("|", "__")


def load_compact(sample_id: str):
    z = np.load(os.path.join(COMPACT, safe(sample_id) + ".npz"))
    return z["mask"], z["bbox"], z["pix"].astype(np.float64)


def band(wl, nm):
    return int(np.argmin(np.abs(wl - nm)))


def dist_stats(v: np.ndarray) -> np.ndarray:
    """8 stats along axis 0 -> shape (8, ...)"""
    q = np.percentile(v, [10, 25, 50, 75, 90], axis=0)
    return np.stack([v.mean(0), q[2], v.std(0), q[3] - q[1], q[0], q[1], q[3], q[4]])


def index_maps(pix: np.ndarray, wl: np.ndarray) -> dict[str, np.ndarray]:
    R = lambda nm: pix[:, band(wl, nm)]  # noqa: E731
    eps = 1e-9
    nd = lambda a, b: (R(a) - R(b)) / np.maximum(R(a) + R(b), eps)  # noqa: E731
    return {
        "NDVI": nd(800, 670),
        "PRI": nd(531, 570),
        "RedEdgeNDVI": nd(800, 720),
        "WBI": R(900) / np.maximum(R(970), eps),
        "NDWI970": nd(860, 970),
    }


def morphology(mask: np.ndarray, bbox: np.ndarray) -> dict[str, float]:
    area = mask.sum()
    h, w = mask.shape
    lab, ncc = ndi.label(mask, structure=np.ones((3, 3)))
    sizes = np.bincount(lab.ravel())[1:]
    er = ndi.binary_erosion(mask, structure=np.ones((3, 3)))
    perim = (mask & ~er).sum()
    ys, xs = np.nonzero(mask)
    pts = np.column_stack([ys, xs]).astype(float)
    try:
        hull = ConvexHull(pts)
        solidity = area / max(hull.volume, 1.0)  # 2-D hull "volume" = area
    except QhullError:
        # Degenerate mask (collinear or <3 ROI pixels): the hull has no area, so the plant
        # fills it by definition. Row-local, unlike imputing from the other acquisitions.
        solidity = 1.0
    cy, cx = (ys.mean() + bbox[0]) / 512.0, (xs.mean() + bbox[2]) / 512.0
    cov = np.cov(pts.T) if len(pts) > 2 else np.eye(2)
    ev = np.sort(np.linalg.eigvalsh(cov))[::-1]
    return {
        "log_area_px": np.log(area),
        "bbox_h": h / 512.0, "bbox_w": w / 512.0, "bbox_aspect": np.log(h / w),
        "extent": area / (h * w),
        "centroid_row": cy, "centroid_col": cx,
        "n_components": float(ncc), "largest_cc_frac": sizes.max() / area,
        "perimeter_to_area": perim / area,
        "compactness": 4 * np.pi * area / max(perim, 1) ** 2,
        "solidity": solidity,
        "elongation": np.sqrt(ev[0] / max(ev[1], 1e-9)),
    }


OFFSETS = [(0, 1), (1, 0), (1, 1), (1, -1)]


def glcm_props(q: np.ndarray, valid: np.ndarray, levels: int = 16) -> dict[str, float]:
    """Symmetric, normalised GLCM averaged over 4 directions at distance 1,
    counting only pairs with both pixels inside the ROI."""
    P = np.zeros((levels, levels))
    H, W = q.shape
    for dy, dx in OFFSETS:
        y0, y1 = max(0, -dy), H - max(0, dy)
        x0, x1 = max(0, -dx), W - max(0, dx)
        a, b = q[y0:y1, x0:x1], q[y0 + dy:y1 + dy, x0 + dx:x1 + dx]
        va, vb = valid[y0:y1, x0:x1], valid[y0 + dy:y1 + dy, x0 + dx:x1 + dx]
        m = va & vb
        np.add.at(P, (a[m], b[m]), 1)
    P = P + P.T
    if P.sum() == 0:
        return dict(contrast=np.nan, homogeneity=np.nan, energy=np.nan, correlation=np.nan)
    P /= P.sum()
    i, j = np.indices(P.shape)
    mu_i, mu_j = (i * P).sum(), (j * P).sum()
    sd_i, sd_j = np.sqrt(((i - mu_i) ** 2 * P).sum()), np.sqrt(((j - mu_j) ** 2 * P).sum())
    return {
        "contrast": ((i - j) ** 2 * P).sum(),
        "homogeneity": (P / (1 + np.abs(i - j))).sum(),
        "energy": np.sqrt((P ** 2).sum()),
        "correlation": ((i - mu_i) * (j - mu_j) * P).sum() / max(sd_i * sd_j, 1e-12),
    }


def texture(mask: np.ndarray, pix: np.ndarray, wl: np.ndarray) -> dict[str, float]:
    idx = index_maps(pix, wl)
    maps = {
        "green550": pix[:, band(wl, 550)], "red670": pix[:, band(wl, 670)],
        "rededge720": pix[:, band(wl, 720)], "nir800": pix[:, band(wl, 800)],
        "NDVI": idx["NDVI"], "WBI": idx["WBI"],
    }
    out = {}
    for name, v in maps.items():
        img = np.zeros(mask.shape)
        img[mask] = v
        lo, hi = np.percentile(v, [2, 98])
        q = np.clip(((img - lo) / max(hi - lo, 1e-12) * 16).astype(int), 0, 15)
        for k, val in glcm_props(q, mask).items():
            out[f"{name}__glcm_{k}"] = val
        # local variance: 3x3 masked variance averaged over ROI pixels
        m = mask.astype(float)
        cnt = ndi.uniform_filter(m, 3) * 9
        s1 = ndi.uniform_filter(img * m, 3) * 9
        s2 = ndi.uniform_filter(img ** 2 * m, 3) * 9
        lv = np.where(cnt > 1, s2 / np.maximum(cnt, 1) - (s1 / np.maximum(cnt, 1)) ** 2, 0)
        out[f"{name}__local_var_rel"] = float(np.sqrt(np.maximum(lv[mask], 0)).mean() / max(np.abs(v).mean(), 1e-12))
        hist = np.bincount(q[mask], minlength=16) / mask.sum()
        hist = hist[hist > 0]
        out[f"{name}__entropy"] = float(-(hist * np.log2(hist)).sum())
    return out


def build_features() -> None:
    md, X, wl = load_dataset()
    os.makedirs(FEAT, exist_ok=True)
    have = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(COMPACT, "*.npz"))}
    ids = [s for s in md.sample_id if safe(s) in have]
    if len(ids) != 240:
        print(f"WARNING: only {len(ids)} of 240 compact records present", flush=True)
    blocks = {k: [] for k in ["dist_all", "pixsnv_all", "index_dist", "morph", "texture", "probe_wbi_ndwi"]}
    names = {}
    row_of = {s: i for i, s in enumerate(md.sample_id)}
    for n, s in enumerate(ids):
        mask, bbox, pix = load_compact(s)
        blocks["dist_all"].append(dist_stats(pix).reshape(-1))  # (8*201,) stat-major order
        # pre-declared variant: same stats on per-pixel SNV spectra (removes per-pixel
        # brightness from illumination/leaf-angle; row-wise, cannot leak)
        ps = (pix - pix.mean(1, keepdims=True)) / np.maximum(pix.std(1, keepdims=True), 1e-9)
        blocks["pixsnv_all"].append(dist_stats(ps).reshape(-1))
        im = index_maps(pix, wl)
        blocks["index_dist"].append(np.concatenate([dist_stats(v) for v in im.values()]))
        mo = morphology(mask, bbox)
        tx = texture(mask, pix, wl)
        blocks["morph"].append(list(mo.values()))
        blocks["texture"].append(list(tx.values()))
        ms = X[row_of[s]]
        wbi_ms = ms[band(wl, 900)] / ms[band(wl, 970)]
        nd_ms = (ms[band(wl, 860)] - ms[band(wl, 970)]) / (ms[band(wl, 860)] + ms[band(wl, 970)])
        blocks["probe_wbi_ndwi"].append([wbi_ms, np.median(im["WBI"]), nd_ms, np.median(im["NDWI970"])])
        names["morph"], names["texture"] = list(mo), list(tx)
        if n % 40 == 0:
            print(f"  features {n}/{len(ids)}", flush=True)
    names["dist_all"] = [f"{st}@{w:.2f}" for st in STAT_NAMES for w in wl]
    names["index_dist"] = [f"{ix}__{st}" for ix in ["NDVI", "PRI", "RedEdgeNDVI", "WBI", "NDWI970"] for st in STAT_NAMES]
    names["probe_wbi_ndwi"] = ["WBI_meanspec", "WBI_roi_median", "NDWI970_meanspec", "NDWI970_roi_median"]
    B = {k: np.asarray(v, dtype=np.float64) for k, v in blocks.items()}
    nb = len(wl)
    sel = lambda stats: np.concatenate([np.arange(STAT_NAMES.index(st) * nb, (STAT_NAMES.index(st) + 1) * nb) for st in stats])  # noqa: E731
    derived = {
        "dist_mean": (B["dist_all"][:, sel(["mean"])], [names["dist_all"][i] for i in sel(["mean"])]),
        "dist_meanstd": (B["dist_all"][:, sel(["mean", "std"])], [names["dist_all"][i] for i in sel(["mean", "std"])]),
        "dist_quantile": (B["dist_all"][:, sel(["median", "p10", "p25", "p75", "p90", "iqr"])],
                          [names["dist_all"][i] for i in sel(["median", "p10", "p25", "p75", "p90", "iqr"])]),
        "dist_all": (B["dist_all"], names["dist_all"]),
        "pixsnv_mean": (B["pixsnv_all"][:, sel(["mean"])], ["pixsnv_" + names["dist_all"][i] for i in sel(["mean"])]),
        "pixsnv_all": (B["pixsnv_all"], ["pixsnv_" + n for n in names["dist_all"]]),
        "index_dist": (B["index_dist"], names["index_dist"]),
        "morph": (B["morph"], names["morph"]),
        "texture": (B["texture"], names["texture"]),
        "spatial": (np.hstack([B["morph"], B["texture"]]), names["morph"] + names["texture"]),
        "probe_wbi": (B["probe_wbi_ndwi"][:, :2], names["probe_wbi_ndwi"][:2]),
        "probe_wbi_ndwi": (B["probe_wbi_ndwi"], names["probe_wbi_ndwi"]),
        # fusion blocks
        "dist_all+spatial": (np.hstack([B["dist_all"], B["morph"], B["texture"]]), names["dist_all"] + names["morph"] + names["texture"]),
        "mean+index_dist+spatial": (np.hstack([B["dist_all"][:, sel(["mean"])], B["index_dist"], B["morph"], B["texture"]]),
                                    [names["dist_all"][i] for i in sel(["mean"])] + names["index_dist"] + names["morph"] + names["texture"]),
    }
    for k, (M, nm) in derived.items():
        bad = ~np.isfinite(M)
        if bad.any():
            # Imputing from a column statistic would mix information across acquisitions
            # before any split exists, so a non-finite descriptor is a hard error: fix the
            # feature function instead. None occurs on either dataset.
            cols = np.unique(np.nonzero(bad)[1])
            raise ValueError(
                f"{k}: {int(bad.sum())} non-finite feature values in columns "
                f"{[nm[c] for c in cols][:5]} - give the descriptor a row-local fallback"
            )
        np.savez(os.path.join(FEAT, f"{k}.npz"), X=M, sample_id=np.array(ids), feature_names=np.array(nm))
        print(f"  saved {k}: {M.shape}", flush=True)
    # sanity: ROI-mean block must equal published mean spectra
    dm = derived["dist_mean"][0]
    ref = X[[row_of[s] for s in ids]]
    print("dist_mean vs published mean spectrum: max abs diff", float(np.abs(dm - ref).max()))
