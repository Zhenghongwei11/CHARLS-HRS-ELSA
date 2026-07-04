#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

OUT="docs/CHECKSUMS.sha256"
rm -f "$OUT"

files=(
  results/submission_tables/Table_1_baseline_characteristics.tsv
  results/submission_tables/Table_2_primary_models.tsv
  results/submission_tables/Table_S3_temporal_order_diagnostic.tsv
  results/submission_tables/Table_S4_attrition_breakdown.tsv
  results/submission_tables/Table_S5_component_comparability_summary.tsv
  results/submission_tables/Table_S6_adl_only_sensitivity.tsv
  results/submission_tables/Table_S7_common_age_65_74_sensitivity.tsv
  results/submission_tables/Table_S8_relative_and_absolute_risk.tsv
  results/submission_tables/Table_S9_missingness_by_isolation.tsv
  results/submission_tables/Table_S10_followup_status_by_isolation.tsv
  results/submission_tables/Table_S11_depression_attenuation.tsv
  results/submission_tables/Table_S12_threshold_tradeoff_analysis.tsv
  plots/publication/figure1_cohort_flow_w2w3.pdf
  plots/publication/figure2_model2_effects_iso2c.pdf
  plots/publication/figure3_iso_distribution.pdf
  plots/publication/figure4_meta_heterogeneity.pdf
  plots/publication/figure5_predicted_probabilities.pdf
  plots/publication/figureS1_depression_overlap.pdf
  plots/publication/figureS2_exposure_definition_sensitivity.pdf
)

for f in "${files[@]}"; do
  if [[ -f "$f" ]]; then
    shasum -a 256 "$f" >> "$OUT"
  else
    echo "WARN: missing $f" >&2
  fi
done

echo "Wrote: $OUT"
