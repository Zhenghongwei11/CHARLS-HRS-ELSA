# Compute plan

## Expected runtime (typical laptop)

- Extraction (`scripts/extract_raw_data.sh`): minutes (zip-dependent)
- Full pipeline (`scripts/reproduce_one_click.sh`): ~10–30 minutes after extraction

## Disk and memory

- Disk: allow ~3–10 GB for raw zips and extracted `.dta` files (provider/download dependent)
- Memory: the analysis scripts are designed for single-machine execution; 8–16 GB RAM is typically sufficient

## Determinism

The core analyses are deterministic given fixed inputs (no stochastic model fitting is used in the main pipeline).

