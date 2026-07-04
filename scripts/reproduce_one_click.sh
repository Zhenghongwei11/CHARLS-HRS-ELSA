#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if ! command -v Rscript >/dev/null 2>&1; then
  echo "ERROR: Rscript not found. Please install R (>=4.0) and try again." >&2
  exit 1
fi

echo "Restoring R environment (renv)..."
Rscript -e "if (!requireNamespace('renv', quietly=TRUE)) install.packages('renv', repos='https://cloud.r-project.org'); renv::restore(prompt=FALSE)"

echo "Extracting required .dta files..."
bash scripts/extract_raw_data.sh

echo "Running component comparability analysis..."
Rscript scripts/component_comparability/run_component_comparability.R

echo "Running descriptives..."
Rscript scripts/descriptives/run_attrition_breakdown_w2w3.R
Rscript scripts/descriptives/run_weighted_iso_distribution.R
Rscript scripts/descriptives/run_weighted_baseline_table1.R

echo "Running primary models + derived quantities..."
Rscript scripts/analysis/run_model2_by_cohort.R
Rscript scripts/analysis/meta_heterogeneity_iso2c.R
Rscript scripts/analysis/run_predicted_probabilities_by_iso_score.R

echo "Running sensitivity / robustness..."
Rscript scripts/analysis/run_exposure_sensitivity_by_cohort.R
Rscript scripts/analysis/run_depression_overlap_sensitivity.R
Rscript scripts/analysis/run_temporal_order_diagnostic.R
Rscript scripts/analysis/run_extended_sensitivity_analyses.R

echo "Exporting figures..."
Rscript scripts/figures/figure1_cohort_flow_w2w3.R
Rscript scripts/figures/figure2_model2_effects_iso2c.R
Rscript scripts/figures/figure3_iso_distribution.R
Rscript scripts/figures/figure4_meta_heterogeneity.R
Rscript scripts/figures/figure5_predicted_probabilities.R
Rscript scripts/figures/figureS1_depression_overlap.R
Rscript scripts/figures/figureS2_exposure_definition_sensitivity.R

echo "Writing checksums..."
bash scripts/write_checksums.sh

echo "DONE."
