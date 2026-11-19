"""Run the Hurley & Boos (2015) LPS tracker (moaap_india/lps_hb.py) for one season and compare with Hunt et al. 2021.
usage: run_lps_hb.py YEAR [T0 T1] [--variant full|t42]
  defaults: YEAR-06-01 .. YEAR-09-30; input May-Sep for the 21-day smoothing.
  --variant (v2 tracker, 18 Nov 2026): 'full' = vorticity at 0.75 deg; 't42' = T42-truncated vorticity from
  data/vort850_t42 (scripts/build_vort_t42.py). With --variant, output goes to data/lps_compare/lps_hb_<variant>_<Y>.csv;
  without it, the old path data/lps_hb_tracks_<Y>.csv is used."""
import sys, glob, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import lps_hb

args = [a for a in sys.argv[1:]]
variant = None
if '--variant' in args:
    i = args.index('--variant'); variant = args[i + 1]; del args[i:i + 2]
Y = args[0]
t0 = args[1] if len(args) > 1 else f'{Y}-06-01'
t1 = args[2] if len(args) > 2 else f'{Y}-09-30T18'
D = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_lps_0p75'
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'


def load(pattern):
    ds = xr.open_mfdataset(sorted(glob.glob(f'{D}/{pattern}')), combine='by_coords').rename({'valid_time': 'time'})
    return ds.drop_vars([v for v in ('number', 'expver') if v in ds.coords]).load()


sfc = load(f'sfc_{Y}_*.nc')
uv = load(f'uv850_{Y}_*.nc').squeeze('pressure_level', drop=True)
clim_t = xr.open_dataset(f'{D}/t850_monthly_JJA_1979_2012.nc').rename({'valid_time': 'time'})['t'].squeeze(drop=True).mean('time')
clim_sp = xr.open_dataset(f'{D}/sp_monthly_JJA_1979_2012.nc').rename({'valid_time': 'time'})['sp'].mean('time')
clim_t = clim_t.sel(latitude=clim_sp.latitude, longitude=clim_sp.longitude)
# global climatology on 0..360 longitudes; analysis grid 20..160E
clim_t = clim_t.assign_coords(longitude=(clim_t.longitude % 360)).sortby('longitude')
clim_sp = clim_sp.assign_coords(longitude=(clim_sp.longitude % 360)).sortby('longitude')

import os
zsf = f'{D}/orography_zs.nc'
zs = xr.open_dataset(zsf).rename({'valid_time': 'time'})['z'].squeeze(drop=True) if os.path.exists(zsf) else None
print('orography filter [Vishnu et al. 2020]:', 'on' if zs is not None else 'OFF (data/era5_lps_0p75/orography_zs.nc missing)', flush=True)
vort = None
if variant == 't42':
    vort = xr.open_dataset(f'{R}/data/vort850_t42/vort850_t42_{Y}.nc')['vort850'].load()
    vort = vort.sel(latitude=uv.latitude, longitude=uv.longitude, method='nearest').assign_coords(
        latitude=uv.latitude, longitude=uv.longitude)
print('variant:', variant or 'default', flush=True)
df = lps_hb.track_lps(uv.u, uv.v, sfc.msl, sfc.u10, sfc.v10, clim_t, clim_sp, t0, t1, zs=zs, vort=vort)
lps = df[df.track_category != 'none (vortex only)']
import os as _os
if variant:
    _os.makedirs(f'{R}/data/lps_compare', exist_ok=True)
    out = f'{R}/data/lps_compare/lps_hb_{variant}_{Y}.csv'
else:
    out = f'{R}/data/lps_hb_tracks_{Y}.csv'
lps.to_csv(out, index=False)
summ = lps.groupby('track_id').agg(start=('time', 'min'), end=('time', 'max'), lat0=('lat', 'first'), lon0=('lon', 'first'),
                                   lat1=('lat', 'last'), lon1=('lon', 'last'), category=('track_category', 'first'),
                                   max_slp_anom=('slp_anom_hPa', 'max'), max_wind=('wind10_max', 'max'))
india = summ[(summ.lon0.between(60, 100)) | (summ.lon1.between(60, 100))]
india = india[(india.lat0.between(5, 30)) | (india.lat1.between(5, 30))]
print(f'{len(summ)} LPS tracks in {t0}..{t1}; {len(india)} touching 60-100E, 5-30N:')
print(india.round(1).to_string())
print('saved', out)
