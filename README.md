# CHARLS–HRS–ELSA: Social isolation proxy and incident functional decline

Reproducibility repository for a harmonized, cross-national cohort analysis using three ageing studies:

- **CHARLS** (China Health and Retirement Longitudinal Study)
- **HRS (RAND HRS)** (Health and Retirement Study; USA)
- **ELSA (UK Data Service SN 5050)** (English Longitudinal Study of Ageing; UK)

The analysis tests whether a brief baseline **isolation/loneliness proxy** (living alone + loneliness) is associated with **incident functional decline** (ADL/IADL limitation) from **Wave 2 (baseline)** to **Wave 3 (follow-up)**, and how cohort context modifies the association.

## What is included

- `scripts/`: end-to-end pipeline (extraction → descriptives → models → sensitivity → figures)
- `results/`: derived result tables (no individual-level data)
- `plots/`: publication-ready PDFs/PNGs for all main and supplementary figures
- `docs/`: data manifest + figure provenance + decision rules + compute notes

## What is not included (by design)

Individual-level cohort data are **not redistributed**. You must obtain access from the data providers and place the raw files locally (see below).

## Quick start

1) **Set up the R environment**

```bash
Rscript -e "install.packages('renv', repos='https://cloud.r-project.org')"
Rscript -e "renv::restore(prompt=FALSE)"
```

2) **Place raw data zips** (restricted access; see `docs/DATA_MANIFEST.tsv`) under:

```text
data/raw/gateway/charls/
data/raw/gateway/hrs/
data/raw/gateway/elsa/
```

3) **Extract the required `.dta` files**

```bash
bash scripts/extract_raw_data.sh
```

4) **Run the full pipeline**

```bash
bash scripts/reproduce_one_click.sh
```

## Expected outputs

- Main tables: `results/submission_tables/Table_1_baseline_characteristics.tsv`, `results/submission_tables/Table_2_primary_models.tsv`
- Sensitivity/robustness tables: `results/submission_tables/Table_S3_placebo_time_falsification.tsv`, `Table_S4_attrition_breakdown.tsv`, `Table_S5_measurement_gate_summary.tsv`
- Main figures: `plots/publication/figure1_cohort_flow_w2w3.pdf` … `figure5_predicted_probabilities.pdf`
- Supplementary figures: `plots/publication/figureS1_depression_overlap.pdf`, `figureS2_exposure_definition_sensitivity.pdf`

## Notes on the Figure 1 “Age eligible” step

“Age eligible (50+)” refers to participants aged **50 years or older** at the Wave 2 baseline (after minimal eligibility/availability filters required for the analytic pipeline). The cohort-specific counts used in Figure 1 come from `results/descriptives/cohort_flow_w2w3.tsv`.

## Citation

See `CITATION.cff` for a ready-to-use citation entry.

