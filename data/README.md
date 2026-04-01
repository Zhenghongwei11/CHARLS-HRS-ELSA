# Data placement (restricted access)

This repository does **not** redistribute individual-level cohort data.

After obtaining access from the data providers, place the raw zip files under:

```text
data/raw/gateway/charls/
data/raw/gateway/hrs/
data/raw/gateway/elsa/
```

Then run:

```bash
bash scripts/extract_raw_data.sh
```

This will create the extracted `.dta` files expected by the analysis scripts under:

```text
data/interim/extracted/charls/H_CHARLS_D_Data.dta
data/interim/extracted/hrs/randhrs1992_2022v1.dta
data/interim/extracted/elsa/gh_elsa_h.dta
```

