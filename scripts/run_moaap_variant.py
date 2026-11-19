"""MOAAP sensitivity runs for 10 Jun - 20 Jul 2006 (same input, domain and period as runs/2006_jun10_jul20 = R0, which used
the MOAAP config.py defaults: MaxPresAnCY -12 hPa, MinPresAnACY +8 hPa, z500_low_anom -120 m, z500_high_anom +80 m).
Variants reproduce the India modifications of a colleague's modified single-file MOAAP (ForceSwitch=True; kept outside
this repository), applied to the current MOAAP package WITHOUT editing its code:
  R1 'thr'  : thresholds only - MaxPresAnCY -2, MinPresAnACY +3, z500_low_anom -15, z500_high_anom +10
  R2 'all'  : R1 + background smoothing window in latitude = 1/3 of the longitude window (3000 km lon x 1000 km lat) for
              the SLP, z500 and 200 hPa jet backgrounds (the callers of smooth_uniform in that file) + front mask where the
              ERA5 surface geopotential exceeds 8500 m2 s-2 (frontal diagnostic set to missing there)
These values have no literature source in the modified file; the runs are a sensitivity test only.
usage: run_moaap_variant.py thr|all   ->  runs/2006_jun10_jul20_<variant>/"""
import sys, os, time, numpy as np, pandas as pd, xarray as xr
from scipy import ndimage
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/MOAAP')
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
import moaap.main as M
import moaap.trackers.cyclones as CYm
import moaap.trackers.jets as JETm
from moaap_india import paths
VAR = sys.argv[1]
assert VAR in ('thr', 'all')
H = f'/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/runs/2006_jun10_jul20_{VAR}'
os.makedirs(H + '/output', exist_ok=True)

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

if VAR == 'all':
    def smooth_uniform_lat3(data, t_smoot, xy_smooth):
        """MOAAP smooth_uniform with the latitude window reduced to 1/3 (as in the modified file)."""
        size = [int(t_smoot), int(xy_smooth / 3), int(xy_smooth)]
        if not np.isnan(data).any():
            return ndimage.uniform_filter(data, size=size)
        U = data.copy(); V_ = data.copy(); V_[np.isnan(U)] = 0
        W = 0 * U + 1; W[np.isnan(U)] = 0
        return ndimage.uniform_filter(V_, size=size) / ndimage.uniform_filter(W, size=size)
    CYm.smooth_uniform = smooth_uniform_lat3          # SLP cyclones/anticyclones and z500 objects
    JETm.smooth_uniform = smooth_uniform_lat3         # 200 hPa jets
    oro = xr.open_dataset(paths.get('ERA5_SURFACE_GEOPOTENTIAL_0P25'))['z'].squeeze(drop=True)
    zs = oro.sel(latitude=xr.DataArray(lat[:, 0], dims='y'), longitude=xr.DataArray(lon[0, :] % 360, dims='x')).values
    assert zs.shape == lon.shape
    high = zs > 8500.0
    print('front mask: high-ground cells', int(high.sum()), 'of', high.size, flush=True)
    _fi = M.frontal_identification
    def frontal_identification_oro(Frontal_Diagnostic, *a, **k):
        FD = np.where(high[None], np.nan, Frontal_Diagnostic)
        return _fi(FD, *a, **k)
    M.frontal_identification = frontal_identification_oro

kw = dict(MaxPresAnCY=-2, MinPresAnACY=3, z500_low_anom=-15, z500_high_anom=10)
print('variant', VAR, kw, flush=True)
t1 = time.time()
M.moaap(lon, lat, tt, 1, np.ones_like(lon),
        slp=A['SLP'], z500=A['Z500'], u200=A['U200'], v200=A['V200'], u850=A['U850'], v850=A['V850'],
        t850=A['T850'], q850=A['Q850'], ivte=A['IVTE'], ivtn=A['IVTN'], pr=A['PR'], tb=A['Tb'],
        DataName='ERA5', OutputFolder=H + '/output/', **kw)
print('MOAAP done in', round(time.time() - t1), 's', flush=True)
