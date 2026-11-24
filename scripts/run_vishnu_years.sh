#!/bin/bash
# Cross-verification of the Vishnu et al. (2020) LPS reproduction, one JJAS season at a time (default 2000-2018).
# Per year: wait for the downloaded inputs (scripts/download_era5_vishnu_extra.py, running separately) ->
#   1 build_psi850.py (psi, below-ground step)  -> compare_psi_vishnu.py (psi values vs catalogue)
#   2 prep_tempest_inputs.py -> run_tempest_lps.sh -> compare_tracks_vishnu.py (tracks vs catalogue)
#   3 delete the large TempestExtremes input copies (te_YEAR/*.nc); keep psi850_6h_YEAR.nc, the track files and logs.
# Log: logs/vishnu_years.log ; per-year logs logs/vishnu_<step>_<Y>.log ; summary data/lps_vishnu_repro_summary.csv
# usage: run_vishnu_years.sh [YEAR ...]
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=/scratch/deleted_monthly/sagar/envs/tempest/bin/python
DD=data/era5_vishnu_0p25
YEARS=${@:-$(seq 2000 2018)}
export OMP_NUM_THREADS=1 PSI_NPROC=${PSI_NPROC:-14}
ready(){ local y=$1 n=0 m v
  for m in 06 07 08 09; do for v in 10m_u_component_of_wind 10m_v_component_of_wind surface_pressure; do
    f=$DD/${v}_0p25_6h_${y}_${m}.nc; [ -s "$f" ] && [ $(stat -c %s "$f") -gt 1000000 ] && n=$((n+1)); done; done
  if [ "$y" = 2018 ]; then for m in 06 07 08 09; do f=$DD/relative_humidity_850_0p25_6h_${y}_${m}.nc; [ -s "$f" ] && n=$((n+1)); done; [ $n -eq 16 ]; else [ $n -eq 12 ]; fi; }
for Y in $YEARS; do
  echo "$(date '+%F %T') $Y waiting for downloads"
  until ready $Y; do sleep 120; done
  echo "$(date '+%F %T') $Y psi"
  [ -s $DD/psi850_6h_$Y.nc ] || $PY scripts/build_psi850.py $Y > logs/vishnu_psi_$Y.log 2>&1 || { echo "$Y psi FAILED: $(tail -1 logs/vishnu_psi_$Y.log)"; continue; }
  $PY scripts/compare_psi_vishnu.py $Y $DD/psi850_6h_$Y.nc > logs/vishnu_psicheck_$Y.log 2>&1
  echo "$(date '+%F %T') $Y psi check: $(grep -A3 'South Asia' logs/vishnu_psicheck_$Y.log | grep 'median relative' | head -1)"
  $PY scripts/prep_tempest_inputs.py $Y > logs/vishnu_prep_$Y.log 2>&1 || { echo "$Y prep FAILED: $(tail -1 logs/vishnu_prep_$Y.log)"; continue; }
  bash scripts/run_tempest_lps.sh $Y > logs/vishnu_te_$Y.log 2>&1 || { echo "$Y TempestExtremes FAILED"; continue; }
  $PY scripts/compare_tracks_vishnu.py $Y > logs/vishnu_tracks_$Y.log 2>&1
  echo "$(date '+%F %T') $Y tracks: $(grep -A3 'moist LPS only' logs/vishnu_tracks_$Y.log | grep -E 'hit ratio|CSI' | tr -s ' ' | tr '\n' ' ')"
  rm -f $DD/te_$Y/{psi,msl,rh850,uv10,zs,lsm}.nc
done
echo "$(date '+%F %T') ALL DONE"
