#!/bin/bash
# GPCP 1DD v1.3 daily (NCEI CDR) for given years into raw_datasets/GPCP_1DD_v1.3 (same folder as 1997-2020). Skips existing files.
# usage: download_gpcp_1dd.sh YEAR [YEAR ...]
OUT=/scratch/deleted_monthly/sagar/raw_datasets/GPCP_1DD_v1.3
URL=https://www.ncei.noaa.gov/data/global-precipitation-climatology-project-gpcp-daily/access
for Y in "$@"; do
  for f in $(curl -s --max-time 60 $URL/$Y/ | grep -o 'gpcp_v01r03_daily_d[0-9]*_c[0-9]*\.nc' | sort -u); do
    [ -s $OUT/$f ] && continue
    curl -s --retry 3 --max-time 120 -o $OUT/$f.part $URL/$Y/$f && mv $OUT/$f.part $OUT/$f
  done
  echo "GPCP $Y done: $(ls $OUT | grep -c d$Y) files"
done
