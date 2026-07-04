# Reproducibility guide

## 1) Data access

All three cohorts require registration/approval. This repository does not redistribute individual-level data.

See `docs/DATA_MANIFEST.tsv` for provider links and local placement expectations.

## 2) Extraction

After downloading the raw zip files into `data/raw/gateway/<cohort>/`, run:

```bash
bash scripts/extract_raw_data.sh
```

This script extracts only the `.dta` files required by the analysis scripts and writes them to `data/interim/extracted/...`.

## 3) Run stages (optional)

You can run stages individually:

```bash
Rscript scripts/component_comparability/run_component_comparability.R
Rscript scripts/descriptives/run_attrition_breakdown_w2w3.R
Rscript scripts/descriptives/run_weighted_iso_distribution.R
Rscript scripts/descriptives/run_weighted_baseline_table1.R
Rscript scripts/analysis/run_model2_by_cohort.R
Rscript scripts/analysis/meta_heterogeneity_iso2c.R
Rscript scripts/analysis/run_predicted_probabilities_by_iso_score.R
Rscript scripts/analysis/run_exposure_sensitivity_by_cohort.R
Rscript scripts/analysis/run_depression_overlap_sensitivity.R
Rscript scripts/analysis/run_temporal_order_diagnostic.R
Rscript scripts/analysis/run_extended_sensitivity_analyses.R
Rscript scripts/figures/figure1_cohort_flow_w2w3.R
Rscript scripts/figures/figure2_model2_effects_iso2c.R
Rscript scripts/figures/figure3_iso_distribution.R
Rscript scripts/figures/figure4_meta_heterogeneity.R
Rscript scripts/figures/figure5_predicted_probabilities.R
Rscript scripts/figures/figureS1_depression_overlap.R
Rscript scripts/figures/figureS2_exposure_definition_sensitivity.R
```

## 4) Provenance

- Figures: `docs/FIGURE_PROVENANCE.tsv`
- Tables: `docs/TABLE_PROVENANCE.tsv`
