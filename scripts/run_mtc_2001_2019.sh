#!/bin/bash
# MTC inputs (monthly CDS requests) + detection/tracking for JJAS 2001-2019 (years without ERA5 pressure-level data on the HPC; 1988-2000 use build_mtc_input_newstor.py).
# Log: logs/mtc_2001_2019.log ; per-year logs logs/mtc_dl_<Y>.log, logs/mtc_<Y>.log
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python
one(){ y=$1
  $PY scripts/download_era5_mtc_year.py $y > logs/mtc_dl_$y.log 2>&1
  n=$(ls data/era5_mtc_1p5/*_1p5_${y}_0[6-9].nc 2>/dev/null | wc -l)
  if [ "$n" -eq 20 ]; then $PY scripts/run_mtc.py $y 06,07,08,09 > logs/mtc_$y.log 2>&1; echo "$(date +%H:%M) $y tracked: $(tail -1 logs/mtc_$y.log)"
  else echo "$(date +%H:%M) $y INCOMPLETE inputs ($n/20 files) - see logs/mtc_dl_$y.log"; fi; }
export -f one; export PY
seq 2001 2019 | grep -v -x 2013 | xargs -P 6 -I{} bash -c 'one {}'
echo "$(date +%H:%M) ALL DONE"
