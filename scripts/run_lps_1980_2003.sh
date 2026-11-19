#!/bin/bash
# LPS check against HB15 Fig 4d (JJAS 1979-2003 counts): both readings of the closed-contour rule ('depth', 'level'),
# full resolution and T42. Log: logs/compare/run_1980_2003.log
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python
log(){ echo "$(date +%H:%M) $*"; }
# 0) regression check of the T42 builder: done 19 Nov (max abs diff 0.0), removed from the batch
# 1) downloads for T42 1980-2000 (background, 4 at a time)
( seq 1980 2000 | xargs -P 4 -I{} sh -c "$PY scripts/download_era5_uv850_global.py {} > logs/compare/dl_uv850_{}.log 2>&1" ; log downloads finished ) &
DL=$!
# 2) full resolution: depth reading 1980-2000 (2001-2003 exist), level reading 1980-2003
( for y in $(seq 1980 2000); do echo "$PY scripts/run_lps_hb.py $y --variant full > logs/compare/full_$y.log 2>&1"; done
  for y in $(seq 1980 2003); do echo "$PY scripts/ablation_lps.py $y level full > logs/compare/abl_level_full_$y.log 2>&1"; done ) | xargs -P 12 -I{} sh -c "{}"
log full-resolution runs finished
wait $DL
# 3) T42 vorticity + T42 runs (depth and level) 1980-2000; level 2001-2003
for y in $(seq 1980 2000); do echo "$PY scripts/build_vort_t42.py $y > logs/compare/vort_t42_$y.log 2>&1"; done | xargs -P 8 -I{} sh -c "{}"
log T42 vorticity built
( for y in $(seq 1980 2000); do echo "$PY scripts/run_lps_hb.py $y --variant t42 > logs/compare/t42_$y.log 2>&1"; done
  for y in $(seq 1980 2003); do echo "$PY scripts/ablation_lps.py $y level t42 > logs/compare/abl_level_t42_$y.log 2>&1"; done ) | xargs -P 12 -I{} sh -c "{}"
log T42 runs finished
grep -l -E "Traceback|Error" logs/compare/full_19*.log logs/compare/t42_19*.log logs/compare/t42_200[0-3].log logs/compare/abl_level_*.log logs/compare/vort_t42_19*.log logs/compare/dl_uv850_*.log 2>/dev/null
log ALL DONE
