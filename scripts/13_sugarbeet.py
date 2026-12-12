"""Extension B (E6): prospective checklist test on ADA 2025 sugar beet.

Plan: docs/preregistration/prospective_checklist_test.md (frozen; Amendments B-1, B-2).
Post-review sensitivity plan (NOT prospective): docs/preregistration/e6_reference_aware_sensitivity.md.

Stages (prospective plan):
  download    MD5-verified download of the 24 drawn archives; extracts the selected runs only
  features    per-cube plant / background / reference spectra (data/interim, git-ignored)
  audit       design audit (IDs, runs, missingness, windows, reference sharing) + provenance
  checks      all pre-specified checklist analyses
  figures     E6 figure
Post-hoc and post-review stages (labelled as such in every output):
  posthoc     uncorrected pre-treatment values with the corrected-image mask (post-hoc, 2026-12-10)
  refaudit    exact shared-reference audit: SHA-256 reference IDs, original folds, overlap (2026-12-12)
  refaware    reference-aware sensitivity analyses (frozen post-review plan, 2026-12-12)

"all" runs the prospective stages only. Usage:
  PYTHONPATH=src python scripts/13_sugarbeet.py --stage refaudit
"""
import argparse

STAGES = ["download", "features", "audit", "checks", "figures"]
EXTRA = ["posthoc", "refaudit", "refaware"]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=STAGES + EXTRA + ["all"], default="all")
    a = ap.parse_args()
    run = STAGES if a.stage == "all" else [a.stage]
    if "download" in run:
        from plant_stress.data.sugarbeet import download
        download()
    if "features" in run:
        from plant_stress.data.sugarbeet import build_features
        build_features()
    if "audit" in run:
        from plant_stress.data.sugarbeet import provenance
        from plant_stress.evaluation.sugarbeet import design_audit, instrumented_plants, physiology_descriptive
        design_audit()
        instrumented_plants()
        physiology_descriptive()
        provenance()
    if "checks" in run:
        from plant_stress.evaluation.sugarbeet import run_checks
        run_checks()
    if "posthoc" in run:
        from plant_stress.evaluation.sugarbeet import posthoc_uncorrected_pre
        posthoc_uncorrected_pre()
    if "refaudit" in run:
        from plant_stress.evaluation.sugarbeet_reference import reference_audit
        reference_audit()
    if "refaware" in run:
        from plant_stress.evaluation.sugarbeet_refaware import run as refaware
        refaware()
    if "figures" in run:
        from plant_stress.reporting.sugarbeet_figures import make_figures
        make_figures()
