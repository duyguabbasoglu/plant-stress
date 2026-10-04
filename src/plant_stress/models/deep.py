"""Phase 6 — two compact, leakage-safe learned spectral-spatial models.

The ACQUISITION is the indivisible unit. Every sampled pixel/patch carries its
acquisition id; train / validation / test acquisition sets are disjoint and
this is asserted on the actual sampled index tables (``assert_patch_disjoint``).
Only acquisition-level aggregated predictions are returned.

A  PCAPatchCNN   spectral PCA fitted ONLY on pixels of training acquisitions
                 (validation and test acquisitions never touch it), 12 components,
                 11x11 patches centred on ROI pixels, compact 2-D CNN.
B  SpectralMIL   bag of ROI pixel spectra (SNV per pixel, stateless) + normalised
                 in-crop x/y; shared MLP encoder; gated-attention pooling; one
                 prediction per acquisition.

Model selection: no architecture search. The ONLY data-dependent choice is the
early-stopping epoch, chosen on a validation SESSION carved out of the training
acquisitions (the chronologically last training session). Target / test labels
never influence anything. No refit after early stopping (documented).
"""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(max(1, (os.cpu_count() or 2) - 2))


# --------------------------------------------------------------------------
# Guards
# --------------------------------------------------------------------------
def assert_patch_disjoint(acq_train: np.ndarray, acq_val: np.ndarray, acq_test: np.ndarray) -> None:
    """Hard guard on the *sampled* unit tables (one entry per pixel/patch)."""
    a, b, c = set(map(str, acq_train)), set(map(str, acq_val)), set(map(str, acq_test))
    for x, y, nm in [(a, b, "train/val"), (a, c, "train/test"), (b, c, "val/test")]:
        if x & y:
            raise AssertionError(f"PATCH LEAKAGE ({nm}): acquisitions {sorted(x & y)[:3]} contribute to both")


# --------------------------------------------------------------------------
# Data containers
# --------------------------------------------------------------------------
@dataclass
class Acq:
    sample_id: str
    mask: np.ndarray  # h x w bool
    pix: np.ndarray  # n x B float32 (row-major within mask)


def snv_pix(P: np.ndarray) -> np.ndarray:
    return (P - P.mean(1, keepdims=True)) / np.maximum(P.std(1, keepdims=True), 1e-6)


# --------------------------------------------------------------------------
# B: MIL
# --------------------------------------------------------------------------
class SpectralMIL(nn.Module):
    def __init__(self, n_bands: int, n_classes: int, hidden: int = 64, use_xy: bool = True, p_drop: float = 0.2):
        super().__init__()
        d_in = n_bands + (2 if use_xy else 0)
        self.use_xy = use_xy
        self.enc = nn.Sequential(nn.Linear(d_in, hidden), nn.ReLU(), nn.Dropout(p_drop), nn.Linear(hidden, hidden), nn.ReLU())
        self.att_v = nn.Linear(hidden, 32)
        self.att_u = nn.Linear(hidden, 32)
        self.att_w = nn.Linear(32, 1)
        self.head = nn.Sequential(nn.Dropout(p_drop), nn.Linear(hidden, n_classes))

    def forward(self, bags: torch.Tensor) -> torch.Tensor:  # (A, K, d)
        h = self.enc(bags)
        a = self.att_w(torch.tanh(self.att_v(h)) * torch.sigmoid(self.att_u(h)))  # (A,K,1)
        a = torch.softmax(a, dim=1)
        return self.head((a * h).sum(1))


def sample_bag(acq: Acq, k: int, rng: np.random.Generator, use_xy: bool, augment: bool) -> np.ndarray:
    n = acq.pix.shape[0]
    idx = rng.choice(n, size=k, replace=n < k)
    x = snv_pix(acq.pix[idx].astype(np.float32))
    if augment:  # within-training-acquisition augmentation only
        x = x * rng.normal(1.0, 0.03) + rng.normal(0, 0.03, size=x.shape).astype(np.float32)
    if use_xy:
        ys, xs = np.nonzero(acq.mask)
        h, w = acq.mask.shape
        xy = np.column_stack([ys[idx] / max(h - 1, 1), xs[idx] / max(w - 1, 1)]).astype(np.float32) - 0.5
        x = np.hstack([x, xy])
    return x.astype(np.float32)


# --------------------------------------------------------------------------
# A: PCA patch CNN
# --------------------------------------------------------------------------
class PCAPatchCNN(nn.Module):
    def __init__(self, c_in: int, n_classes: int, width: int = 32, p_drop: float = 0.3):
        super().__init__()
        self.net = nn.Sequential(
            nn.Conv2d(c_in + 1, width, 3, padding=1), nn.BatchNorm2d(width), nn.ReLU(),
            nn.Conv2d(width, width, 3, padding=1), nn.BatchNorm2d(width), nn.ReLU(), nn.MaxPool2d(2),
            nn.Conv2d(width, 2 * width, 3, padding=1), nn.BatchNorm2d(2 * width), nn.ReLU(),
            nn.AdaptiveAvgPool2d(1), nn.Flatten(), nn.Dropout(p_drop), nn.Linear(2 * width, n_classes),
        )

    def forward(self, x):
        return self.net(x)


class TrainPCA:
    """PCA on SNV'd pixel spectra of TRAINING acquisitions only."""

    def __init__(self, n_comp: int = 12, max_pix: int = 40000, seed: int = 0):
        self.n_comp, self.max_pix, self.seed = n_comp, max_pix, seed

    def fit(self, train_acqs: list[Acq]):
        rng = np.random.default_rng(self.seed)
        per = max(1, self.max_pix // max(len(train_acqs), 1))
        P = np.vstack([snv_pix(a.pix[rng.choice(len(a.pix), size=min(per, len(a.pix)), replace=False)]) for a in train_acqs])
        self.mu_ = P.mean(0)
        U, S, Vt = np.linalg.svd(P - self.mu_, full_matrices=False)
        self.W_ = Vt[: self.n_comp].astype(np.float32)
        Z = (P - self.mu_) @ self.W_.T
        self.zsd_ = Z.std(0) + 1e-6
        self.fitted_on_ = sorted(a.sample_id for a in train_acqs)
        return self

    def transform_acq(self, acq: Acq) -> np.ndarray:
        """h x w x (C+1): PCA scores (standardised) with 0 outside ROI + mask channel."""
        Z = ((snv_pix(acq.pix) - self.mu_) @ self.W_.T) / self.zsd_
        img = np.zeros(acq.mask.shape + (self.n_comp + 1,), np.float32)
        img[acq.mask, : self.n_comp] = Z
        img[acq.mask, self.n_comp] = 1.0
        return img


def sample_patches(img: np.ndarray, mask: np.ndarray, n: int, size: int, rng, augment: bool) -> np.ndarray:
    r = size // 2
    pad = np.pad(img, ((r, r), (r, r), (0, 0)))
    ys, xs = np.nonzero(mask)
    idx = rng.choice(len(ys), size=n, replace=len(ys) < n)
    out = np.stack([pad[ys[i]:ys[i] + size, xs[i]:xs[i] + size] for i in idx])  # (n,s,s,C)
    if augment:
        k = rng.integers(0, 4)
        out = np.rot90(out, k, axes=(1, 2))
        if rng.random() < 0.5:
            out = out[:, :, ::-1]
    return np.ascontiguousarray(out.transpose(0, 3, 1, 2))


# --------------------------------------------------------------------------
# Training loop shared by both models
# --------------------------------------------------------------------------
def _class_weights(y_idx: np.ndarray, n_classes: int) -> torch.Tensor:
    c = np.bincount(y_idx, minlength=n_classes).astype(np.float32)
    return torch.tensor(c.sum() / np.maximum(c, 1) / n_classes)


def train_and_predict(
    kind: str, acqs: dict[str, Acq], labels: dict[str, str], train_ids: list[str], val_ids: list[str],
    test_ids: list[str], classes: list[str], seed: int, epochs: int = 60, patience: int = 15,
    bag_k: int = 256, n_patch_train: int = 24, n_patch_eval: int = 64, patch: int = 11, n_eval_bags: int = 8,
) -> dict:
    from sklearn.metrics import balanced_accuracy_score

    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    cidx = {c: i for i, c in enumerate(classes)}
    ytr = np.array([cidx[labels[s]] for s in train_ids])
    wts = _class_weights(ytr, len(classes))
    n_bands = next(iter(acqs.values())).pix.shape[1]

    if kind == "mil":
        model = SpectralMIL(n_bands, len(classes))
        imgs = None
    else:
        pca = TrainPCA(12, seed=seed).fit([acqs[s] for s in train_ids])
        assert set(pca.fitted_on_) == set(train_ids), "PCA must be fitted on training acquisitions only"
        imgs = {s: pca.transform_acq(acqs[s]) for s in train_ids + val_ids + test_ids}
        model = PCAPatchCNN(12, len(classes))
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-3)

    def batch_train():
        order = rng.permutation(len(train_ids))
        unit_acq = []
        for start in range(0, len(order), 16):
            ids = [train_ids[i] for i in order[start:start + 16]]
            if kind == "mil":
                xb = torch.tensor(np.stack([sample_bag(acqs[s], bag_k, rng, True, True) for s in ids]))
                yb = torch.tensor([cidx[labels[s]] for s in ids])
                unit_acq += ids
            else:
                xs = [sample_patches(imgs[s], acqs[s].mask, n_patch_train, patch, rng, True) for s in ids]
                xb = torch.tensor(np.concatenate(xs))
                yb = torch.tensor(np.repeat([cidx[labels[s]] for s in ids], n_patch_train))
                unit_acq += list(np.repeat(ids, n_patch_train))
            yield xb, yb
        batch_train.units = unit_acq

    @torch.no_grad()
    def predict(ids: list[str]) -> tuple[np.ndarray, list[str]]:
        model.eval()
        erng = np.random.default_rng(seed + 999)  # fixed eval sampling
        probs, units = [], []
        for s in ids:
            if kind == "mil":
                xb = torch.tensor(np.stack([sample_bag(acqs[s], bag_k, erng, True, False) for _ in range(n_eval_bags)]))
                units += [s] * n_eval_bags
            else:
                xb = torch.tensor(sample_patches(imgs[s], acqs[s].mask, n_patch_eval, patch, erng, False))
                units += [s] * n_patch_eval
            probs.append(torch.softmax(model(xb), -1).mean(0).numpy())  # acquisition-level aggregation
        model.train()
        return np.stack(probs), units

    best, best_state, best_ep, bad, hist = -1.0, None, 0, 0, []
    for ep in range(epochs):
        model.train()
        for xb, yb in batch_train():
            loss = F.cross_entropy(model(xb), yb, weight=wts)
            opt.zero_grad()
            loss.backward()
            opt.step()
        if ep == 0:
            train_units = list(batch_train.units)
        pv, val_units = predict(val_ids)
        if ep == 0:
            _, test_units = predict(test_ids[:1] if test_ids else [])
            assert_patch_disjoint(np.array(train_units), np.array(val_units), np.array(test_units))
        yv = np.array([cidx[labels[s]] for s in val_ids])
        vb = balanced_accuracy_score(yv, pv.argmax(1))
        hist.append(vb)
        if vb > best + 1e-9:
            best, best_ep, bad = vb, ep, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    model.load_state_dict(best_state)
    pt, test_units = predict(test_ids)
    assert_patch_disjoint(np.array(train_units), np.array(val_units), np.array(test_units))
    return {"pred": [classes[i] for i in pt.argmax(1)], "proba": pt, "best_epoch": best_ep,
            "val_bacc": best, "val_curve": hist, "n_train_units_epoch0": len(train_units)}
