#!/usr/bin/env python3
"""Stage 07 - error analysis, paper figures, human-readable tables, key numbers, self-audit.

Reads saved tables only (no model fitting); everything runs in a couple of minutes and
does not need downloaded data except the potato raw files for the audit's split re-check.

Stages (run in this order by --stage all)
------
errors       Per-session / per-class error analysis of primary predictions (weeds S1/S5,
             potato P1/P2/P4): bacc with CI, macro-F1, confusion, dominant-class collapse.
             -> outputs/tables/error_analysis/
tables       Main tables -> outputs/tables/*.csv (dataset_summary, protocols, baseline_results,
             shift_results, representation_results, deep_model_results, external_validation,
             source_validity, sensitivity_results, spectral_variance_partition,
             per_session_errors, ...)
figures      Main figures fig1-fig7 -> outputs/figures/; supplement figS1-S4 -> outputs/figures/supplement/
             (figS5-S7 are produced by scripts/02 --stage eda)
key-numbers  outputs/tables/key_numbers.csv: every quoted number with source table and filter
audit        docs/SELF_AUDIT.md: split/selection/leakage re-checks, traceability of every
             number quoted in README.md and docs/, stale-path scan

Example
-------
  python scripts/07_make_outputs.py --stage all
"""

from __future__ import annotations

import argparse

STAGES = ["errors", "tables", "figures", "key-numbers", "audit"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=STAGES + ["all"])
    args = ap.parse_args()
    for stage in STAGES if args.stage == "all" else [args.stage]:
        if stage == "errors":
            from plant_stress.analysis import error_analysis
            error_analysis.run()
        elif stage == "tables":
            from plant_stress.reporting import figures_tables
            figures_tables.make_tables()
        elif stage == "figures":
            from plant_stress.reporting import figures_tables
            figures_tables.make_figures()
        elif stage == "key-numbers":
            from plant_stress.reporting import key_numbers
            key_numbers.run()
        elif stage == "audit":
            from plant_stress.reporting import self_audit
            self_audit.run()


if __name__ == "__main__":
    main()
