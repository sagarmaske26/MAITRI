#!/bin/bash
# Run every layer for one year and make the India animation for a chosen window.
# usage: scripts/run_year.sh YEAR START END            e.g. scripts/run_year.sh 2021 2021-06-20T00 2021-07-20T18
# Needs (see RUN_ANY_YEAR.md): preprocessed ERA5 MOAAP input for YEAR (config/paths_local.json); data/era5_lps_0p75/{sfc,uv850}_YEAR_*.nc;
# data/era5_mtc_1p5/*_1p5_YEAR_*.nc; data/ivt_daily/ivt_daily_YEAR.nc (+ data/ivt_p85_1980_2020.nc);
# GPCP 1DD covering YEAR (and data/miso_index_gpcp.csv for YEAR > 2020).
# Each step is skipped when its output already exists (delete the output to redo it).
set -e
Y=$1; T0=$2; T1=$3
R=/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python
cd $R; mkdir -p logs
RUN=runs/${Y}_${T0:0:10}_${T1:0:10}
step() { echo "[$(date +%H:%M)] $*"; }

[ -s data/miso_layer_$Y.nc ]      || { step "MISO layer";  $PY scripts/build_miso.py $Y        > logs/miso_$Y.log 2>&1; }
[ -s data/lps_hb_tracks_$Y.csv ]  || { step "LPS (Hurley & Boos 2015)"; $PY scripts/run_lps_hb.py $Y > logs/lps_hb_$Y.log 2>&1; }
[ -s data/mtc_tracks_$Y.csv ]     || { step "MTC (Kushwaha et al.)";    $PY scripts/run_mtc.py $Y    > logs/mtc_$Y.log 2>&1; }
[ -s data/ar_india_$Y.nc ]        || { step "India ARs (Mahto et al. 2023)"; $PY scripts/run_ar_india.py $Y > logs/ar_india_$Y.log 2>&1; }
ls $RUN/output/*ObjectMasks*.nc >/dev/null 2>&1 || { step "MOAAP ($T0 .. $T1, ~1 h, ~140 GB RAM)"; $PY scripts/run_moaap.py $Y $T0 $T1 > logs/moaap_$Y.log 2>&1; }
step "overlay animation"
$PY scripts/make_overlay.py $RUN $Y $T0 $T1 6 overlay_$Y --mtc data/mtc_tracks_$Y.csv \
    --lps-hb data/lps_hb_tracks_$Y.csv --ar data/ar_india_$Y.nc > logs/overlay_$Y.log 2>&1
step "done: $RUN/overlay_$Y.html (.gif); logs in logs/*_$Y.log"
