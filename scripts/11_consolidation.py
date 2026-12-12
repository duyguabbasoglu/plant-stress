"""Consolidation analyses (Phases 1, 2, 5, 6, 7). Stages:

  headlines   recompute headline balanced accuracies + unit-cluster CIs, leakage/structure checks
  krka        Potato-CV leave-one-Krka-control-out sensitivity of R1 (~25 min)
  fulltiles   fetch 40 complete Potato-CV tiles (seed-fixed sample; ~1 min, ~250 MB not kept)
  prefix      compare 8-line prefix vs full tiles
  lettuce     lettuce record-structure / bank design checks
  maize       maize day-0 audit (orientation, duplicated pots, exchangeable nulls)
  e1          Potato-NW dimension-matched modality check
  calibration ranking / threshold / calibration analysis (fixed probabilistic LR)
  methods     exploratory methods M1-M4 (plan frozen in docs/preregistration/methods_exploratory.md)
  figures     figures C1-C6 and results table
  readme      compact README figure (sugar beet pre-treatment controls; reads saved tables only)

Review corrections (2026-12-10; docs/extension/REVIEW_CORRECTIONS_2026-12-10.md):
  review      recompute every interval affected by the clustered-bootstrap correction from SAVED
              predictions (no refits except calibration summaries), the Potato-NW modality x protocol
              interaction, the lettuce metadata-vs-spectra comparison and the maize prediction-swap tests.
              Run `krka` and `e1` again as well; they refit.
Usage: PYTHONPATH=src python scripts/11_consolidation.py --stage <stage>
"""
import argparse

from plant_stress.evaluation import calibration, consolidation, maize_vib, methods_exploratory, potato2021
from plant_stress.evaluation import potato_physiology as pp
from plant_stress.reporting import consolidation_figures

STAGES = {
    "headlines": lambda: (consolidation.recompute_headlines(), consolidation.structure_checks()),
    "krka": consolidation.krka_leave_one_out,
    "fulltiles": consolidation.fetch_fulltile_sample,
    "prefix": consolidation.prefix_vs_full,
    "lettuce": consolidation.lettuce_design_checks,
    "maize": consolidation.maize_day0_audit,
    "e1": consolidation.e1_dimension_matched,
    "calibration": calibration.run,
    "methods": methods_exploratory.run,
    "figures": consolidation_figures.make_all,
    "readme": consolidation_figures.fig_readme_pretreatment,
    "review": lambda: (pp.resummarise(), pp.run_audit(), pp.interaction_modality_by_protocol(), potato2021.summarise(),
                       calibration.summarise(), methods_exploratory.resummarise(), maize_vib.summarise(),
                       consolidation.lettuce_metadata_vs_spectra()),
}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=list(STAGES), required=True)
    STAGES[ap.parse_args().stage]()
