"""Convert each verified masked cube into a compact, loss-free ROI record.

A masked cube is 512x512x204 float64 (428 MB in memory) with NaN outside the
plant ROI. For each acquisition we store, in data/interim/roi_pixels/:

  mask   bool   bounding-box crop of the ROI mask (h x w)
  bbox   int    (row0, row1, col0, col1) in the 512x512 frame, inclusive
  pix    f32    ROI pixel spectra in row-major order of the crop (n x 201 QC bands)

Integrity: the ROI mean recomputed from the cube is compared with the published
mean spectrum (data/processed/spectra.npy); results go to
outputs/tables/data_audit/cube_integrity.csv. The stage is incremental: it only
processes cubes verified in the fetch manifest and skips finished records, so it
can run while the fetch is still in progress.
"""

from __future__ import annotations

import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import scipy.io as sio

from plant_stress.data.loader import load_dataset
from plant_stress.utils.common import PROCESSED, ROI_PIXELS, ROOT, TABLES_AUDIT

COMPACT = ROI_PIXELS
MANIFEST = os.path.join(TABLES_AUDIT, "masked_cube_manifest.csv")
INTEG = os.path.join(TABLES_AUDIT, "cube_integrity.csv")


def safe(sample_id: str) -> str:
    return sample_id.replace("|", "__")


def run(limit: int = 0) -> None:
    args = SimpleNamespace(limit=limit)
    os.makedirs(COMPACT, exist_ok=True)
    md, X, wl = load_dataset()
    keep = np.load(os.path.join(PROCESSED, "band_mask.npy"))
    Xfull = np.load(os.path.join(PROCESSED, "spectra.npy"))
    row_of = {s: i for i, s in enumerate(md.sample_id)}
    man = pd.read_csv(MANIFEST, dtype=str)
    man = man[man.verified == "True"]
    integ = pd.read_csv(INTEG).set_index("sample_id").to_dict("index") if os.path.exists(INTEG) else {}
    n_new = 0
    for _, r in man.iterrows():
        out = os.path.join(COMPACT, safe(r.sample_id) + ".npz")
        if os.path.exists(out) and r.sample_id in integ:
            continue
        if r.sample_id not in row_of:
            raise RuntimeError(f"cube {r.sample_id} not in metadata")
        cube = sio.loadmat(os.path.join(ROOT, r.local_path), variable_names=["maskedCube"])["maskedCube"]
        if cube.shape != (512, 512, 204):
            raise RuntimeError(f"unexpected shape {cube.shape} for {r.sample_id}")
        fin = np.isfinite(cube)
        valid = fin.all(axis=2)
        partial = int((fin.any(axis=2) & ~valid).sum())
        ys, xs = np.nonzero(valid)
        r0, r1, c0, c1 = ys.min(), ys.max(), xs.min(), xs.max()
        crop_mask = valid[r0:r1 + 1, c0:c1 + 1]
        pix204 = cube[r0:r1 + 1, c0:c1 + 1][crop_mask]  # row-major order
        del cube, fin
        np.savez_compressed(out, mask=crop_mask, bbox=np.array([r0, r1, c0, c1]),
                            pix=pix204[:, keep].astype(np.float32))
        pub = Xfull[row_of[r.sample_id]]
        mine = pix204.mean(axis=0)
        integ[r.sample_id] = {
            "n_pixels": int(valid.sum()), "partial_nan_pixels": partial,
            "bbox_h": int(r1 - r0 + 1), "bbox_w": int(c1 - c0 + 1),
            "min_refl": float(pix204[:, keep].min()), "max_refl": float(pix204[:, keep].max()),
            "frac_refl_gt1": float((pix204[:, keep] > 1).mean()),
            "meanspec_max_abs_diff_qc": float(np.abs(mine - pub)[keep].max()),
            "meanspec_corr_qc": float(np.corrcoef(mine[keep], pub[keep])[0, 1]),
        }
        n_new += 1
        if n_new % 10 == 0:
            pd.DataFrame.from_dict(integ, orient="index").rename_axis("sample_id").to_csv(INTEG)
            print(f"  extracted {n_new} (total {len(integ)})", flush=True)
        if args.limit and n_new >= args.limit:
            break
    pd.DataFrame.from_dict(integ, orient="index").rename_axis("sample_id").to_csv(INTEG)
    print(f"new {n_new}; total extracted {len(integ)} of 240")
