#!/bin/bash
# Worker for the 2000-2018 cross-verification of the Vishnu et al. (2020) LPS reproduction (replaces run_vishnu_years.sh,
# 23 Nov 2026: fixed year lists left pipelines idle while other years' data had arrived).
# Several workers run at once; each repeatedly takes the first year whose downloads are complete and that no other worker
# has claimed (claim = mkdir of a lock directory, atomic), processes it, and exits when every year is done.
# Per year: build_psi850 -> compare_psi_vishnu -> prep_tempest_inputs -> run_tempest_lps.sh -> compare_tracks_vishnu
#           -> delete the large TempestExtremes input copies (keep psi850_6h_YEAR.nc, tracks, logs) -> DONE marker.
# Log: logs/vishnu_worker_<N>.log ; per-year logs logs/vishnu_<step>_<Y>.log ; summary data/lps_vishnu_repro_summary.csv
# usage: run_vishnu_worker.sh N [YEAR ...]     (default years 2000-2018)
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
W=$1; shift
PY=/scratch/deleted_monthly/sagar/envs/tempest/bin/python
DD=data/era5_vishnu_0p25
LOCK=$DD/locks; mkdir -p $LOCK
YEARS=${@:-$(seq 2000 2018)}
export OMP_NUM_THREADS=1 PSI_NPROC=${PSI_NPROC:-8}
ready(){ local y=$1 n=0 m v f
  for m in 06 07 08 09; do for v in 10m_u_component_of_wind 10m_v_component_of_wind surface_pressure; do
    f=$DD/${v}_0p25_6h_${y}_${m}.nc; [ -s "$f" ] && [ $(stat -c %s "$f") -gt 1000000 ] && n=$((n+1)); done; done
  if [ "$y" = 2018 ]; then for m in 06 07 08 09; do f=$DD/relative_humidity_850_0p25_6h_${y}_${m}.nc; [ -s "$f" ] && n=$((n+1)); done; [ $n -eq 16 ]; else [ $n -eq 12 ]; fi; }
process(){ local Y=$1
  echo "$(date '+%F %T') [w$W] $Y psi"
  [ -s $DD/psi850_6h_$Y.nc ] || $PY scripts/build_psi850.py $Y > logs/vishnu_psi_$Y.log 2>&1 || { echo "$(date '+%F %T') [w$W] $Y psi FAILED: $(tail -1 logs/vishnu_psi_$Y.log)"; return 1; }
  $PY scripts/compare_psi_vishnu.py $Y $DD/psi850_6h_$Y.nc > logs/vishnu_psicheck_$Y.log 2>&1
  echo "$(date '+%F %T') [w$W] $Y psi check: $(grep -A3 'South Asia' logs/vishnu_psicheck_$Y.log | grep 'median relative' | head -1)"
  $PY scripts/prep_tempest_inputs.py $Y > logs/vishnu_prep_$Y.log 2>&1 || { echo "$(date '+%F %T') [w$W] $Y prep FAILED: $(tail -1 logs/vishnu_prep_$Y.log)"; return 1; }
  bash scripts/run_tempest_lps.sh $Y > logs/vishnu_te_$Y.log 2>&1 || { echo "$(date '+%F %T') [w$W] $Y TempestExtremes FAILED"; return 1; }
  $PY scripts/compare_tracks_vishnu.py $Y > logs/vishnu_tracks_$Y.log 2>&1 || { echo "$(date '+%F %T') [w$W] $Y compare FAILED: $(tail -1 logs/vishnu_tracks_$Y.log)"; return 1; }
  echo "$(date '+%F %T') [w$W] $Y tracks: $(grep -A3 'moist LPS only' logs/vishnu_tracks_$Y.log | grep -E 'hit ratio|CSI' | tr -s ' ' | tr '\n' ' ')"
  rm -f $DD/te_$Y/{psi,msl,rh850,uv10,zs,lsm}.nc
  touch $LOCK/$Y.done; }
while true; do
  left=0; took=0
  for Y in $YEARS; do
    [ -e $LOCK/$Y.done ] && continue
    left=$((left+1))
    ready $Y || continue
    mkdir $LOCK/$Y.claim 2>/dev/null || continue          # another worker has it
    took=1; process $Y || touch $LOCK/$Y.failed
    break
  done
  [ $left -eq 0 ] && { echo "$(date '+%F %T') [w$W] ALL DONE"; exit 0; }
  if [ $took -eq 0 ]; then
    # nothing claimable: stop if every remaining year is claimed or failed, else wait for downloads
    rem=0; for Y in $YEARS; do [ -e $LOCK/$Y.done ] || [ -d $LOCK/$Y.claim ] || rem=$((rem+1)); done
    [ $rem -eq 0 ] && { echo "$(date '+%F %T') [w$W] no unclaimed years left - exiting"; exit 0; }
    sleep 60
  fi
done
