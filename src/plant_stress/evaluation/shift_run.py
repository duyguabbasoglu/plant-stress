"""Run the S0–S5 shift protocols for one representation.

Representations: see :mod:`plant_stress.features.representations`.

Outputs (outputs/tables/shift/):
  predictions_<rep>.csv   one row per (task, protocol, split, test acquisition)
  selection_<rep>.csv     configuration selected on training rows only
  exploratory_<rep>.csv   test bacc of every candidate config (NOT primary)
"""

from __future__ import annotations

import os
import time

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation.protocols import candidate_configs, run_protocols
from plant_stress.features.representations import load_representation
from plant_stress.utils.common import LOGS, SEED, TABLES_SHIFT, set_seed

OUT = TABLES_SHIFT
ALL_PROTOCOLS = "S0,S0p,S1,S2,S2m,S3,S4,S5"


def run(rep: str = "mean_spectrum", protocols: str = ALL_PROTOCOLS, tasks: str = "five_way,binary",
        exclude_disputed: bool = False, families: str = "") -> None:
    set_seed()
    md, X, _ = load_dataset()
    F, snv = load_representation(rep, md, X)
    tag = rep
    if exclude_disputed:
        keep = ~(md["description_treatment"].notna() & (md["description_treatment"] != md["treatment"])).to_numpy()
        md, F = md[keep].reset_index(drop=True), F[keep]
        tag += "__excl_disputed"
    configs = candidate_configs(families.split(",")) if families else None
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    logf = open(os.path.join(LOGS, f"03_shift_run_{tag}.log"), "w")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    t0 = time.time()
    log(f"rep={rep} n={len(md)} features={F.shape[1]} snv={snv} seed={SEED}")
    preds, sel, expl = run_protocols(
        md, F, tag, snv, tasks=tuple(tasks.split(",")), protocols=tuple(protocols.split(",")),
        seed=SEED, configs=configs, log=log,
    )
    suffix = "" if protocols == ALL_PROTOCOLS else "__" + protocols.replace(",", "")
    preds.to_csv(os.path.join(OUT, f"predictions_{tag}{suffix}.csv"), index=False)
    sel.to_csv(os.path.join(OUT, f"selection_{tag}{suffix}.csv"), index=False)
    expl.to_csv(os.path.join(OUT, f"exploratory_{tag}{suffix}.csv"), index=False)
    log(f"done in {time.time() - t0:.0f}s")
    logf.close()
