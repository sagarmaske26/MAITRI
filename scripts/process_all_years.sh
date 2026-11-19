#!/bin/bash
# Background driver: for every year whose inputs are complete, build the layers that do not exist yet
# (LPS Hurley & Boos, MTC Kushwaha, MISO layer). Loops until nothing is left to do or all downloads have stopped.
# usage: nohup scripts/process_all_years.sh > logs/process_all_years.log 2>&1 &
R=/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india; PY=~/.conda/envs/env_1/bin/python; cd $R
YEARS="2021 $(seq 2001 2022 | grep -v -x 2021) $(seq 1980 2000)"
while true; do
  todo=0
  for Y in $YEARS; do
    nl=$(ls data/era5_lps_0p75/sfc_${Y}_*.nc data/era5_lps_0p75/uv850_${Y}_*.nc 2>/dev/null | wc -l)
    ns=$(ls data/era5_lps_0p75/sfc_${Y}_season.nc data/era5_lps_0p75/uv850_${Y}_season.nc 2>/dev/null | wc -l)
    if [ ! -s data/lps_hb_tracks_$Y.csv ]; then
      if [ "$nl" -ge 12 ] || [ "$ns" -eq 2 ]; then echo "$(date +%H:%M) LPS $Y"; $PY scripts/run_lps_hb.py $Y 2>&1 | grep -v getfattr > logs/lps_hb_$Y.log
      else todo=1; fi
    fi
    nm=$(ls data/era5_mtc_1p5/*_1p5_${Y}_0[6-9].nc 2>/dev/null | wc -l)
    [ -s data/era5_mtc_1p5/surface_pressure_1p5_${Y}_season.nc ] && [ $(ls data/era5_mtc_1p5/*_1p5_${Y}_season.nc | wc -l) -eq 5 ] && nm=20
    if [ $Y -ge 2001 ] && [ ! -s data/mtc_tracks_$Y.csv ]; then
      if [ "$nm" -ge 20 ]; then echo "$(date +%H:%M) MTC $Y"; $PY scripts/run_mtc.py $Y 2>&1 | grep -v getfattr > logs/mtc_$Y.log
      else todo=1; fi
    fi
    if [ $Y -ge 1998 ] && [ ! -s data/miso_layer_$Y.nc ]; then
      if [ $Y -le 2020 ] || [ -s data/miso_index_gpcp.csv ]; then echo "$(date +%H:%M) MISO $Y"; $PY scripts/build_miso.py $Y 2>&1 | grep -v getfattr > logs/miso_$Y.log
      else todo=1; fi
    fi
  done
  [ $todo -eq 0 ] && { echo "$(date +%H:%M) all done"; break; }
  pgrep -f "download_era5_(lps|mtc_year)" > /dev/null || { echo "$(date +%H:%M) downloads stopped; remaining years lack inputs"; break; }
  sleep 600
done
