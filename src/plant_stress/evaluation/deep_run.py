"""Run the two compact learned models over the key shift protocols.

Protocols: S1 (both species), S5 (both directions), S3 (both directions x 2
shared dates). S2 predictions are the S5 predictions restricted to the shared
dates: the S2 and S5 training sets are identical, so for a fixed seed the fitted
model is the same one (recorded; no separate S2 fit is run).

Validation (early stopping only):
  >= 3 training sessions : the chronologically LAST training session
  <  3 training sessions : 20% of training acquisitions, whole acquisitions,
                           stratified by session x class
Both are carved from training acquisitions only.

Outputs (appended per split, resumable):
  outputs/tables/deep/predictions_deep.csv   (model, seed, task, protocol, split, sample_id, y_true, y_pred)
  outputs/tables/deep/runs_deep.csv          (best epoch, val bacc, sizes, seconds)
"""

from __future__ import annotations

import os
import time

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedShuffleSplit

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import check_split, enumerate_splits
from plant_stress.models.deep import Acq, train_and_predict
from plant_stress.utils.common import ROI_PIXELS, SEED, TABLES_DEEP

OUT = TABLES_DEEP
COMPACT = ROI_PIXELS


def val_split(train_ids, sessions, labels, seed):
    ts = sorted({sessions[s] for s in train_ids})
    if len(ts) >= 3:
        va = [s for s in train_ids if sessions[s] == ts[-1]]
        return [s for s in train_ids if sessions[s] != ts[-1]], va, "last_session"
    strata = np.array([f"{sessions[s]}|{labels[s]}" for s in train_ids])
    sss = StratifiedShuffleSplit(1, test_size=0.2, random_state=seed)
    a, b = next(sss.split(np.zeros(len(train_ids)), strata))
    return [train_ids[i] for i in a], [train_ids[i] for i in b], "stratified_20pct_acq"


def run(models: str = "mil,cnn", seeds: str = "0,1,2", tasks: str = "five_way", epochs: int = 60,
        patience: int = 15) -> None:
    os.makedirs(OUT, exist_ok=True)
    md, X, _ = load_dataset()
    t0 = time.time()
    acqs = {}
    for s in md.sample_id:
        z = np.load(os.path.join(COMPACT, s.replace("|", "__") + ".npz"))
        acqs[s] = Acq(s, z["mask"], z["pix"])
    print(f"loaded {len(acqs)} acquisitions in {time.time() - t0:.0f}s", flush=True)
    sessions = dict(zip(md.sample_id, md.session_date.astype(str)))
    splits = enumerate_splits(md, SEED, ("S1", "S3", "S5"))
    pred_path, run_path = os.path.join(OUT, "predictions_deep.csv"), os.path.join(OUT, "runs_deep.csv")
    done = set()
    if os.path.exists(run_path):
        r = pd.read_csv(run_path)
        done = set(zip(r.model, r.seed, r.task, r.split_key))
    sid = md.sample_id.to_numpy()
    for task in tasks.split(","):
        col = "treatment" if task == "five_way" else "stress_binary"
        labels = dict(zip(md.sample_id, md[col]))
        classes = sorted(md[col].unique())
        for model in models.split(","):
            for seed in [int(x) for x in seeds.split(",")]:
                for sp in splits:
                    key = f"{sp.protocol}|{sp.split_id}"
                    if (model, seed, task, key) in done:
                        continue
                    check_split(md, sp)
                    tr_all = list(sid[sp.tr])
                    te = list(sid[sp.te])
                    tr, va, vrule = val_split(tr_all, sessions, labels, SEED + seed)
                    assert not (set(tr) & set(va)) and not ((set(tr) | set(va)) & set(te))
                    t1 = time.time()
                    res = train_and_predict(model, acqs, labels, tr, va, te, classes, seed=SEED + seed,
                                            epochs=epochs, patience=patience)
                    sec = time.time() - t1
                    rows = [{"model": model, "seed": seed, "task": task, "protocol": sp.protocol, "split_id": sp.split_id,
                             "source": sp.source, "target": sp.target, "target_date": sp.target_date,
                             "sample_id": s, "session_date": sessions[s], "y_true": labels[s], "y_pred": p}
                            for s, p in zip(te, res["pred"])]
                    pd.DataFrame(rows).to_csv(pred_path, mode="a", header=not os.path.exists(pred_path), index=False)
                    tb = balanced_accuracy_score([labels[s] for s in te], res["pred"])
                    run = {"model": model, "seed": seed, "task": task, "split_key": key, "val_rule": vrule,
                           "n_train": len(tr), "n_val": len(va), "n_test": len(te), "best_epoch": res["best_epoch"],
                           "val_bacc": res["val_bacc"], "test_bacc": tb, "seconds": sec}
                    pd.DataFrame([run]).to_csv(run_path, mode="a", header=not os.path.exists(run_path), index=False)
                    print(f"{model:3} seed={seed} {task:8} {key:34} val={vrule:20} ep={res['best_epoch']:2d} "
                          f"val_bacc={res['val_bacc']:.3f} test_bacc={tb:.3f} {sec:.0f}s", flush=True)
