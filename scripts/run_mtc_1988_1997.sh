#!/bin/bash
# MTC inputs (monthly CDS requests) + detection/tracking for JJAS 1988-1997 (IMD MTC events of Choudhury et al. 2018 before 1998).
# Log: logs/mtc_1988_1997.log ; per-year logs logs/mtc_dl_<Y>.log, logs/mtc_<Y>.log
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python
one(){ y=$1
  $PY scripts/download_era5_mtc_year.py $y > logs/mtc_dl_$y.log 2>&1
  n=$(ls data/era5_mtc_1p5/*_1p5_${y}_0[6-9].nc 2>/dev/null | wc -l)
  if [ "$n" -eq 20 ]; then $PY scripts/run_mtc.py $y 06,07,08,09 > logs/mtc_$y.log 2>&1; echo "$(date +%H:%M) $y tracked: $(tail -1 logs/mtc_$y.log)"
  else echo "$(date +%H:%M) $y INCOMPLETE inputs ($n/20 files) - see logs/mtc_dl_$y.log"; fi; }
export -f one; export PY
seq 1988 1997 | xargs -P 2 -I{} bash -c 'one {}'
echo "$(date +%H:%M) ALL DONE"
