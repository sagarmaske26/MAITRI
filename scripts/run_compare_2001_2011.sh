#!/bin/bash
# Build T42 vorticity and run both LPS variants (full, t42) for 2001-2011 (overlap with HB15 1979-2012).
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python
for y in $(seq 2001 2011); do
  ( $PY scripts/run_lps_hb.py $y --variant full > logs/compare/full_$y.log 2>&1
    [ -f data/vort850_t42/vort850_t42_$y.nc ] || $PY scripts/build_vort_t42.py $y > logs/compare/vort_t42_$y.log 2>&1
    $PY scripts/run_lps_hb.py $y --variant t42 > logs/compare/t42_$y.log 2>&1
    echo "$y done: full $(grep -c . data/lps_compare/lps_hb_full_$y.csv) t42 $(grep -c . data/lps_compare/lps_hb_t42_$y.csv)" ) &
done
wait
grep -l -E "Traceback|Error" logs/compare/*.log
echo ALL DONE
