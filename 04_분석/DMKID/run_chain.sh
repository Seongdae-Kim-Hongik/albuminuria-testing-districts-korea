#!/bin/bash
# run_chain.sh - part of the analysis code for: Who gets the annual kidney test? Glucose awareness, ongoing treatment, and living alone
# in the geography of albuminuria testing among Korean adults with diabetes. MIT License. Code only; no data are included.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(cd "$HERE/../.." && pwd)"
mkdir -p "$ROOT/02_패널" "$ROOT/00_shp" "$HERE/gate/tables" "$HERE/results_std3"
cp "$DMKID_MASTER" "$ROOT/02_패널/MASTER_시군구_연도_wide.parquet"
for e in shp shx dbf cpg; do cp "${DMKID_SHP%.shp}.$e" "$ROOT/00_shp/final.$e"; done
cp "$DMKID_GRAPH" "$HERE/graph_593.graph"
cd "$ROOT"
python3 01_스크립트/99DK45_build_pool_fh.py
ST_VER=std3 python3 01_스크립트/80_build_disease_panel_v.py DMKID
export ST_GRAPH="$HERE/graph_593.graph" ST_THREADS=1 ST_VER=std3
FH="$ROOT/01_스크립트/81fh_dmkid45.R"
ST_FH_ONLY=S0,S2,S3 Rscript "$FH" DMKID
ST_FH_ONLY=S7 ST_MV_STOP=1 Rscript "$FH" DMKID
ST_FH_ONLY=S7 ST_MV_RANGE=1-100 Rscript "$FH" DMKID
ST_FH_ONLY=S7 ST_MV_RANGE=101-200 Rscript "$FH" DMKID
ST_FH_ONLY=S7,S4,S5,S6,S8,S9 Rscript "$FH" DMKID
ST_FH_ONLY=S10,S11,S12,S13,S14,S16,S17,S18,S19,S20 Rscript "$FH" DMKID
ST_FH_ONLY=S21 Rscript "$FH" DMKID
ST_FH_ONLY=S44 Rscript "$FH" DMKID
python3 "$HERE/90_dmkid45_numbers.py"
