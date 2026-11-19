"""MOAAP, all trackers, ERA5 hourly 10 Jun - 20 Jul 2006, all longitudes, 30S-60N (preprocessed ERA5 MOAAP input; location in config/paths_local.json)."""
import sys, time, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/MOAAP')
from moaap import moaap
H = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/runs/2006_jun10_jul20'
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import paths
src = paths.get('MOAAP_INPUT', 2006)
t0 = time.time()
d = xr.open_dataset(src).sel(time=slice('2006-06-10T00', '2006-07-20T23'))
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
