#!/bin/bash
# Steps 2-4 of the Vishnu et al. (2020) LPS tracker with TempestExtremes, 6-hourly data.
# Commands copied from Vishnu's Run_tempest_lps.sh (Zenodo 3890646; 6-hourly block). Only changes:
#   * option names of TempestExtremes 2.4.2: StitchNodes --format -> --in_fmt, --minlength 5 -> --mintime 5 (5 time steps)
#   * the 6-hourly block names the surface-geopotential column "zs" but thresholds "zhi" (printing slip) -> "zs" used throughout;
#     the published catalogue shows the zs <= 8000 rule was applied (100 % of tracks satisfy it)
#   * the column Vishnu calls "sp" is the max 10 m wind within 3 deg -> named "wind" here
#   * NO RH threshold at stitching: the published catalogue contains heat lows (only 51.5 % of tracks reach RH >= 85 % on >= 1 day);
#     moist LPS vs heat low is split afterwards, as in Vishnu's Python_Moist_LPS_heat_low.py
#   * detection limited to 35S-35N (the published catalogue covers exactly 35S-35N); closed contours still use the global field
# usage: run_tempest_lps.sh YEAR      inputs: data/era5_vishnu_0p25/te_YEAR/ (scripts/prep_tempest_inputs.py)
set -e
Y=$1
TE=/scratch/deleted_monthly/sagar/envs/tempest/bin
D=/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_vishnu_0p25/te_$Y
cd $D
echo "$(date '+%F %T') DetectNodes"
$TE/DetectNodes --in_data "psi.nc;msl.nc;rh850.nc;uv10.nc;zs.nc;lsm.nc" \
  --out LPS_candidates.txt \
  --searchbymin "PSI" --mergedist 5.0 \
  --closedcontourcmd "PSI,12.5e5,10,0" \
  --outputcmd "PSI,min,0;msl,min,3;RH,avg,3;zs,max,2;lsm,max,0;_VECMAG(u10,v10),max,3;msl,minix,3.0" \
  --minlat -35 --maxlat 35 > detectnodes.log 2>&1
echo "$(date '+%F %T') StitchNodes"
$TE/StitchNodes --in LPS_candidates.txt --out LPS_output.txt \
  --in_fmt "lon,lat,strf850,slp,rh,zs,lsm,wind,minmslix" \
  --range 3.0 --mintime 5 --maxgap 2 \
  --threshold "zs,<=,8000.,4" > stitchnodes.log 2>&1
echo "$(date '+%F %T') NodeFileEditor"
$TE/NodeFileEditor --in_nodefile LPS_output.txt --out_nodefile LPS_track.txt \
  --in_data "msl.nc;uv10.nc" \
  --in_fmt "lon,lat,strf850,slp,rh,zs,lsm,wind,minmslix" \
  --calculate "deltaslp=max_closed_contour_delta(msl,10,minmslix);acepsl=eval_acepsl(msl,10.0);ace=eval_ace(u10,v10,3.0);pdi=eval_pdi(u10,v10,3.0);ike=eval_ike(u10,v10,3.0)" \
  --out_fmt "lon,lat,strf850,slp,deltaslp,wind,rh,zs,lsm,acepsl,ace,pdi,ike" > nodefileeditor.log 2>&1
echo "$(date '+%F %T') done: $(grep -c start LPS_track.txt) tracks"
