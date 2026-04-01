# Statistical decision rules

This document records minimal, reviewer-facing reporting conventions used throughout the pipeline.

## Primary estimand

- Cohort-specific association between baseline isolation score (0/1/2) and incident functional decline (Wave 2 → Wave 3) among participants functionally intact at baseline.
- Models are fit **within cohort** using survey-weighted logistic regression with cohort-appropriate design variables where available.

## Rounding and formatting

- Odds ratios and confidence limits are reported to **2 decimal places**.
- P values are reported to **3 decimal places**, with values `<0.001` shown as `<0.001`.

## Multiplicity

The analysis is organized around a small number of pre-specified contrasts (score 1 vs 0; score 2 vs 0). Sensitivity analyses are interpreted as robustness/diagnostic checks rather than confirmatory tests.

