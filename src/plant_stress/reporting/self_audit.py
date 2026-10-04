"""Final self-audit. Re-checks saved artefacts (not code intentions):

A1 train/test disjointness and date exclusion, re-derived from saved selection logs and
   predictions for every representation (weeds) and from the potato split enumerator.
A2 primary predictions come from the source-selected configuration.
A3 learned models: no test acquisition in training/validation.
A4 potato: plant-grouped protocols really have no plant overlap; true plant IDs used.
A5 figures/tables are generated only from CSV tables (static check).
A6 every decimal number quoted in README.md and docs/ appears (rounded) in some saved
   table under outputs/tables; unmatched numbers are listed.
A7 no references to paths that no longer exist in docs, README or code.

Writes docs/SELF_AUDIT.md
"""

from __future__ import annotations

import glob
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

from plant_stress.data.loader import load_dataset
from plant_stress.evaluation import potato as rp
from plant_stress.evaluation.protocols import check_split, enumerate_splits
from plant_stress.utils.common import DOCS, ROOT, SEED, TABLES, TABLES_DEEP, TABLES_POTATO, TABLES_SHIFT

# Documents that quote results. DATASET.md / DATASET_AUDIT.md are excluded on purpose: their
# numbers describe the published archives (file sizes, band spacing), not anything this
# repository computes, so they cannot and should not appear in outputs/tables.
DOCS_CHECKED = ("README.md", "docs/METHODOLOGY.md", "docs/REPRODUCIBILITY.md")


def run() -> None:
    report, fails = [], []

    def ok(name, cond, detail=""):
        report.append(f"- [{'x' if cond else ' '}] **{name}** {detail}")
        if not cond:
            fails.append(name)

    md, X, wl = load_dataset()
    species_of = dict(zip(md.sample_id, md.species))

    splits = {(s.protocol, s.split_id): s for s in enumerate_splits(md, SEED)}
    for s in splits.values():
        check_split(md, s)
    ok("A1a split enumerator guards", True, f"({len(splits)} weeds splits re-checked)")
    pred_files = sorted(glob.glob(os.path.join(TABLES_SHIFT, "predictions_*.csv")))
    n_checked, a2_bad, a1_bad = 0, [], []
    for pf in pred_files:
        rep = os.path.basename(pf)[len("predictions_"):-4]
        P = pd.read_csv(pf, dtype=str).fillna("")
        S = pd.read_csv(pf.replace("predictions_", "selection_"), dtype=str).fillna("")
        E = pd.read_csv(pf.replace("predictions_", "exploratory_"), dtype=str).fillna("")
        E["bacc"] = E.bacc.astype(float)
        mdx = md
        if "excl_disputed" in rep:
            keep = ~(md.description_treatment.notna() & (md.description_treatment != md.treatment))
            mdx = md[keep].reset_index(drop=True)
        sp_x = {(s.protocol, s.split_id): s for s in enumerate_splits(mdx, SEED)}
        sid = mdx.sample_id.to_numpy()
        for (task, proto, split), G in P.groupby(["task", "protocol", "split_id"]):
            s = sp_x[(proto, split)]
            test_ids, train_ids = set(sid[s.te]), set(sid[s.tr])
            if set(G.sample_id) != test_ids or (train_ids & set(G.sample_id)):
                a1_bad.append((rep, task, proto, split))
            sel = S[(S.task == task) & (S.protocol == proto) & (S.split_id == split)].iloc[0]
            if proto in ("S1", "S3") and s.excluded_date in sel.train_dates.split(";"):
                a1_bad.append((rep, task, proto, split, "excluded date in train"))
            if proto in ("S2", "S2m", "S3", "S5") and {species_of[i] for i in G.sample_id} & {species_of[i] for i in train_ids}:
                a1_bad.append((rep, task, proto, split, "species overlap"))
            prim = balanced_accuracy_score(G.y_true, G.y_pred)
            ex = E[(E.task == task) & (E.protocol == proto) & (E.split_id == split)]
            sel_b = ex[ex.config == sel.selected].bacc
            if len(sel_b) != 1 or abs(sel_b.iloc[0] - prim) > 1e-9:
                a2_bad.append((rep, task, proto, split))
            n_checked += 1
    ok("A1b saved test sets == protocol test sets, disjoint from training; S1/S3 dates excluded; no species overlap",
       not a1_bad, f"({n_checked} split×task×rep cells; problems: {a1_bad[:3]})")
    ok("A2 primary predictions == source-selected configuration (not target-best)", not a2_bad,
       f"({n_checked} cells; mismatches: {a2_bad[:3]})")

    tb, tot = 0, 0
    for pf in pred_files:
        E = pd.read_csv(pf.replace("predictions_", "exploratory_"), dtype=str).fillna("")
        S = pd.read_csv(pf.replace("predictions_", "selection_"), dtype=str).fillna("")
        E["bacc"] = E.bacc.astype(float)
        for (task, proto, split), ex in E[E.protocol.isin(["S2", "S3", "S5"])].groupby(["task", "protocol", "split_id"]):
            sel = S[(S.task == task) & (S.protocol == proto) & (S.split_id == split)].selected.iloc[0]
            tot += 1
            tb += int(ex.bacc.max() > ex[ex.config == sel].bacc.iloc[0] + 1e-9)
    report.append(f"  - informative: in {tb}/{tot} cross-species splits a different (target-selected) config would have scored higher; "
                  "those numbers appear only in exploratory_best_*.csv")

    Pd = pd.read_csv(os.path.join(TABLES_DEEP, "predictions_deep.csv"), dtype=str)
    bad3 = []
    for (m, seed, task, proto, split), G in Pd.groupby(["model", "seed", "task", "protocol", "split_id"]):
        s = splits[(proto, split)]
        if set(G.sample_id) != set(md.sample_id.to_numpy()[s.te]) or set(G.sample_id) & set(md.sample_id.to_numpy()[s.tr]):
            bad3.append((m, seed, task, proto, split))
    ok("A3 learned-model test acquisitions == protocol test set and never in train/val pool", not bad3,
       f"({Pd.groupby(['model', 'seed', 'task', 'protocol', 'split_id']).ngroups} runs; runtime patch guard also asserted in every run; {bad3[:3]})")
    ok("A3b only acquisition-level predictions saved (one row per test acquisition per run)",
       not Pd.duplicated(["model", "seed", "task", "protocol", "split_id", "sample_id"]).any())

    pmd, _, _, _ = rp.load_potato("vnir")
    bad4 = []
    for protocol, sid_, tr, te, inner in rp.enumerate_potato_splits(pmd, SEED):
        try:
            rp.check_potato_split(pmd, protocol, tr, te)
        except AssertionError as e:
            bad4.append((protocol, sid_, str(e)))
    PP = pd.read_csv(os.path.join(TABLES_POTATO, "potato_predictions.csv"))
    ok("A4 potato: true plant IDs (70) drive grouping; P1/P4/P4f plant-disjoint; P2/P4 session-disjoint",
       not bad4 and PP.plant_id.nunique() == 70, f"({bad4[:2]})")

    src = open(ROOT / "src" / "plant_stress" / "reporting" / "figures_tables.py").read()
    ok("A5 figure/table module reads only saved tables (no model fitting)",
       not re.search(r"from plant_stress\.(models|evaluation\.(protocols import run|shift_run|deep_run|potato))|\.fit\(", src))

    vals = set()
    for f in glob.glob(os.path.join(TABLES, "**", "*.csv"), recursive=True):
        if "predictions" in f or "perm_null" in f or "per_band" in f or "confusion" in f:
            continue
        try:
            d = pd.read_csv(f, low_memory=False)
        except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError):
            continue  # a malformed table has no numbers to trace; A1/A2 cover the ones that matter
        for c in d.columns:
            if d[c].dtype == bool:
                continue
            v = pd.to_numeric(d[c], errors="coerce").dropna().to_numpy(dtype=float)
            vals.update(np.round(v, 3).tolist())
            vals.update(np.round(-v, 3).tolist())
        for c in d.select_dtypes(object).columns:
            for s in d[c].dropna().astype(str):
                for x in re.findall(r"-?\d+\.\d+", s):
                    vals.add(round(float(x), 3))
    def _walk(o):
        if isinstance(o, dict):
            for v in o.values():
                _walk(v)
        elif isinstance(o, list):
            for v in o:
                _walk(v)
        elif isinstance(o, (int, float)) and not isinstance(o, bool):
            vals.update({round(float(o), 3), round(-float(o), 3)})

    import json

    for f in glob.glob(os.path.join(TABLES, "**", "*.json"), recursive=True):
        _walk(json.load(open(f)))
    vals_str = {f"{v:.3f}" for v in vals}
    vals_2dp = {f"{round(v, 2):.2f}" for v in vals}
    allowed = {"0.200", "0.500", "0.100", "0.050", "0.025"}
    for doc in DOCS_CHECKED:
        path = ROOT / doc
        if not path.exists():
            ok(f"A6 numbers in {doc} traceable to saved tables", False, "(document missing)")
            continue
        txt = open(path).read()
        txt = re.sub(r"doi:\S+|https?://\S+|\d{4}-\d{2}-\d{2}|arXiv\.\d+\.\d+|\d+\.\d+\.\d+", "", txt)
        nums = re.findall(r"(?<![\w.])[−-]?\d+\.\d{2,3}(?![\d.])", txt)
        miss = []
        for n in nums:
            x = float(n.replace("−", "-"))
            if f"{x:.3f}" in vals_str or f"{x:.3f}" in allowed or f"{-x:.3f}" in vals_str:
                continue
            if len(n.split(".")[1]) == 2 and (f"{x:.2f}" in vals_2dp or f"{-x:.2f}" in vals_2dp):
                continue
            miss.append(n)
        ok(f"A6 numbers in {doc} traceable to saved tables", len(set(miss)) == 0,
           f"({len(nums)} numbers; untraced: {sorted(set(miss))[:25]})")

    stale = re.compile(r"outputs_v2|docs_v2|paper/|scripts/\d\d_[a-z_]+\.py|data/cube_features|data/raw_meta")
    hits = []
    files = [ROOT / "README.md", *sorted(Path(ROOT, "src").rglob("*.py")), *sorted(Path(ROOT, "scripts").glob("*.py")),
             *sorted(Path(ROOT, "tests").glob("*.py")),
             *[p for p in sorted(DOCS.rglob("*.md")) if p.name != "SELF_AUDIT.md"]]
    valid_scripts = {p.name for p in Path(ROOT, "scripts").glob("*.py")}
    for f in files:
        if f.name == "self_audit.py":  # this module names the patterns it searches for
            continue
        for i, line in enumerate(open(f, encoding="utf-8"), 1):
            for mt in stale.finditer(line):
                if mt.group(0).startswith("scripts/") and os.path.basename(mt.group(0)) in valid_scripts:
                    continue
                hits.append(f"{f.relative_to(ROOT)}:{i}:{mt.group(0)}")
    ok("A7 no references to paths that no longer exist", not hits, f"({hits[:10]})")

    out = ["# Self-audit (auto-generated by `python scripts/07_make_outputs.py --stage audit`)", "", *report, "",
           f"**Failures: {len(fails)}** {fails}", "",
           "Test suite: `pytest -q`."]
    open(DOCS / "SELF_AUDIT.md", "w").write("\n".join(out) + "\n")
    print("\n".join(out))
