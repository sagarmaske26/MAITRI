"""MOAAP (unchanged upstream), all trackers, ERA5 hourly, all longitudes, 30S-60N, for any period of a year that has
preprocessed ERA5 MOAAP input (hourly, global 0.25 deg; location in config/paths_local.json, key MOAAP_INPUT).
usage: run_moaap.py YEAR T0 T1    e.g. run_moaap.py 2021 2021-06-20T00 2021-07-20T23   -> runs/<YEAR>_<T0>_<T1>/
Memory: ~140 GB peak for 41 days."""
import sys, time, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/MOAAP')
from moaap import moaap
Y, T0, T1 = sys.argv[1], sys.argv[2], sys.argv[3]
import os
H = f'/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/runs/{Y}_{T0[:10]}_{T1[:10]}'
os.makedirs(H + '/output', exist_ok=True)
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import paths
src = paths.get('MOAAP_INPUT', Y)
t0 = time.time()
d = xr.open_dataset(src).sel(time=slice(T0, T1))
lat1d = d['lat'].values[:, 0] if d['lat'].ndim == 2 else d['lat'].values
yy = np.where((lat1d >= -30) & (lat1d <= 60))[0]
d = d.isel(y=slice(yy.min(), yy.max() + 1))
V = ['SLP', 'Z500', 'U200', 'V200', 'U850', 'V850', 'T850', 'Q850', 'IVTE', 'IVTN', 'PR', 'Tb']
A = {}
for v in V:
    A[v] = d[v].values.astype('float32'); print('read', v, A[v].shape, round(time.time() - t0), 's', flush=True)
lon, lat = d['lon'].values, d['lat'].values
if lon.ndim == 1: lon, lat = np.meshgrid(lon, lat)
tt = pd.to_datetime(d['time'].values)
print('read', len(tt), 'steps', tt[0], tt[-1], 'lat', lat[0, 0], lat[-1, 0], flush=True)
xr.Dataset({'PR': (('time', 'y', 'x'), A['PR'])}, coords={'time': tt}).assign(lat=(('y', 'x'), lat), lon=(('y', 'x'), lon)).to_netcdf(H + '/input_PR.nc')
t1 = time.time()
moaap(lon, lat, tt, 1, np.ones_like(lon),
      slp=A['SLP'], z500=A['Z500'], u200=A['U200'], v200=A['V200'], u850=A['U850'], v850=A['V850'],
      t850=A['T850'], q850=A['Q850'], ivte=A['IVTE'], ivtn=A['IVTN'], pr=A['PR'], tb=A['Tb'],
      DataName='ERA5', OutputFolder=H + '/output/')
print('MOAAP done in', round(time.time() - t1), 's', flush=True)
