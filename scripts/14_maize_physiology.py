"""Extension A (E5): maize physiology vs spectra across time.

Plan: docs/preregistration/maize_physiology_vs_spectra.md (frozen; Amendment A-1).

Stages: audit (alignment, no modelling) | predict | summarise | figures
Usage: PYTHONPATH=src python scripts/14_maize_physiology.py --stage all
"""
import argparse
import warnings

STAGES = ["audit", "predict", "summarise", "figures"]

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=STAGES + ["all"], default="all")
    run = STAGES if (s := ap.parse_args().stage) == "all" else [s]
    from plant_stress.evaluation import maize_physiology as mp
    if "audit" in run:
        mp.alignment_audit()
    for e in ("TF", "DR"):
        if "predict" in run:
            mp.predictions(e)
        if "summarise" in run:
            mp.summarise(e)
    if "figures" in run:
        from plant_stress.reporting.maize_physiology_figures import make_figures
        make_figures()
