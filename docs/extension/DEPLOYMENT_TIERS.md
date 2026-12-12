# Deployment-matched evaluation tiers (Amendment A1 to the E2 plan)

Code: `src/plant_stress/evaluation/deployment_tiers.py`
(`scripts/08_potato2021.py --stage tiers`). Tables: `outputs/tables/deployment_tiers/`.

**Why.** A literature objection is that leave-one-session-out is a worst case: real monitoring
often has some reference plants in each new session. Two cheaper deployment scenarios were
therefore pre-specified before any Potato-CV spectrum was modelled.
- **Fixed model:** SNV, then StandardScaler, then L2 logistic regression with C = 0.1,
  class-balanced. It was chosen without data.
- **Draws:** 20 seeded draws per held-out session.

| Tier | What the new session provides | Generalisation claimed |
|---|---|---|
| k = 0 | nothing (plain unseen session) | unseen session |
| R6 sparse testing | 3 labelled plants per class from the new session | calibrated deployment, not unseen-session generalisation |
| R7 control-referenced | 3 known untreated control plants; their mean spectrum is subtracted | requires reference plants |

## Results (mean over held-out sessions; Δ vs k = 0 with 2.5–97.5 % range over draws)

| Dataset | k = 0 | R6 | R6 Δ | R7 | R7 Δ | Status |
|---|---|---|---|---|---|---|
| Potato-NW, 3 sessions | 0.421 (AUC 0.33) | 0.486 | +0.065 (0.026 to 0.113) | 0.471 | +0.049 (0.018 to 0.083) | exploratory |
| Potato-CV, 5 sessions, K = 4 | 0.539 | 0.557 | +0.017 (−0.005 to 0.049) | 0.559 | +0.019 (−0.016 to 0.042) | pre-specified |
| Potato-CV, K = 2 | 0.533 | 0.535 | +0.002 (−0.020 to 0.024) | 0.532 | −0.001 (−0.030 to 0.025) | pre-specified |

**Reading.** Three labelled plants per class, or a control reference, give at most a few points
and never restore usable accuracy:
- in Potato-NW, accuracy stays below 0.5 in two of three held-out sessions;
- in Potato-CV, the tiers start from an already weak baseline.

In these data, the failure to generalise across sessions cannot be fixed by cheap in-session
calibration of a spectral classifier. This is a negative but practically relevant result. It
argues for physiological or reference-based measurements in each session, rather than for
recalibration.
