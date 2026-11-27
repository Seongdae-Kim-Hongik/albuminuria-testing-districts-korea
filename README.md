# albuminuria-testing-districts-korea

Analysis code for the article "Who gets the annual kidney test? Glucose awareness, ongoing treatment, and living alone in the geography of albuminuria testing among Korean adults with diabetes".

Code only. No data, intermediate panels, or results are included. MIT License. Archived at https://doi.org/10.5281/zenodo.24574364.

## What the code does
1. `01_스크립트/99DK45_build_pool_fh.py` reads the reference district database (read-only) and writes the outcome file
   (annual microalbuminuria testing among adults aged 30+ with diagnosed diabetes, Korea Community Health Survey, age-sex standardised
   rate and standard error, logit transform and delta-method sampling variance) and the covariate pool for 229 districts, 2011-2024.
2. `01_스크립트/80_build_disease_panel_v.py` (with `_st_config.py` and `_var_labels.csv`) builds the analysis panel from the
   prespecified set file `04_분석/DMKID/sets_DMKID_std3.json` and `hypothesis_table_DMKID.csv` (fixed before model fitting).
3. `01_스크립트/81fh_dmkid45.R` fits the spatiotemporal Fay-Herriot models in R-INLA (BYM2 spatial term on a 593-edge graph,
   RW1 and exchangeable year effects, exchangeable district-year effect) and all sensitivity analyses (stages S0-S44).
   `kh_constraints.R` builds the Knorr-Held type II-IV constraint matrices.
4. `04_분석/DMKID/90_dmkid45_numbers.py` collects every number reported in the article into one JSON file.
5. `04_분석/DMKID/run_chain.sh` runs steps 1-4 in order.

## Inputs (not included)
Set these environment variables before running `run_chain.sh`:
- `DMKID_DB`: reference district SQLite database compiled from public sources (Korean Statistical Information Service and public registers)
- `DMKID_MASTER`: district-year master panel (parquet) with district keys, population, and area
- `DMKID_SHP`: district boundary shapefile
- `DMKID_GRAPH`: 593-edge district adjacency graph (INLA graph format)

## Software
Python 3.9 (pandas, numpy, geopandas), R 4.6.0 with INLA 25.10.19, sf, spdep, jsonlite, arrow, dplyr. Models use `num.threads = "1:1"` and fixed seeds. WAIC and DIC values can differ slightly between INLA versions; odds ratios were reproduced byte-identically with the versions above.

## Korean identifiers
Some strings remain in Korean because they are identifiers, not text: folder names (`01_스크립트/`, `02_패널/`, `04_분석/`),
the master panel file name, source column names of Korean statistical tables (for example the sex ratio and older-population share columns),
province names used to group districts into regions, and keywords that the configuration reader uses to recognise transform rules.
The full list (file, line, string) is in `hangul_exceptions.txt`.

## Citation
Kim S. Who gets the annual kidney test? Glucose awareness, ongoing treatment, and living alone in the geography of albuminuria testing among Korean adults with diabetes. Analysis code, version 1.0.0. https://doi.org/10.5281/zenodo.24574364

## License
MIT
