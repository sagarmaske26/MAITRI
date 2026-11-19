"""Detect and track MTCs for one season exactly as in Kushwaha et al. (2021, 2023): ERA5 6-hourly, 27 levels
1000-100 hPa, 1.5 deg grid (see moaap_india/mtc.py for every rule and its source).
usage: run_mtc.py YEAR [MONTHS] [--src newstor]   e.g. run_mtc.py 2021 06,07,08,09   (default: every month downloaded for YEAR)
  --src newstor: inputs from data/era5_mtc_1p5_newstor (scripts/build_mtc_input_newstor.py, 1988-2000, 5-39.5N 66-99E);
                 outputs get the suffix _newstor
Inputs: data/era5_mtc_1p5/*_1p5_YEAR_MM.nc (scripts/download_era5_mtc_year.py).
Outputs: data/mtc_candidates_YEAR.csv, data/mtc_tracks_YEAR.csv.
(The first 0.5 deg version with our own choices is kept as scripts/run_mtc_v0_0p5deg.py, superseded.)"""
import sys, glob, numpy as np, pandas as pd, xarray as xr
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import mtc
args = sys.argv[1:]
SUF = ''
D = f'{R}/data/era5_mtc_1p5'
if '--src' in args:
    i = args.index('--src'); src_ = args[i + 1]; del args[i:i + 2]
    assert src_ == 'newstor'; D = f'{R}/data/era5_mtc_1p5_newstor'; SUF = '_newstor'
Y = args[0]
MON = args[1].split(',') if len(args) > 1 else sorted({f[-5:-3] for f in glob.glob(f'{D}/surface_pressure_1p5_{Y}_*.nc')})
if glob.glob(f'{D}/surface_pressure_1p5_{Y}_season.nc'):
    op = lambda v: xr.open_dataset(f'{D}/{v}_1p5_{Y}_season.nc')   # season-mode download (Jun-Sep in one file)
else:
    op = lambda v: xr.open_mfdataset([f'{D}/{v}_1p5_{Y}_{m}.nc' for m in MON], combine='by_coords')
z, u, v, q = (op(n) for n in ('geopotential', 'u_component_of_wind', 'v_component_of_wind', 'specific_humidity'))
sp = op('surface_pressure')
T = 'valid_time'
u, v, q, z, sp = (d.sortby('latitude') for d in (u['u'], v['v'], q['q'], z['z'], sp['sp']))
u, v, q, z, sp = (d.squeeze(drop=True) if 'number' in d.dims else d for d in (u, v, q, z, sp))
tt = pd.DatetimeIndex(np.intersect1d(u[T].values, sp[T].values))
lev = u.pressure_level.values
lat, lon = u.latitude.values, u.longitude.values
assert len(lev) == 27 and lev.max() == 1000 and lev.min() == 100, lev
assert abs(lat[1] - lat[0] - 1.5) < 1e-6 and abs(lon[1] - lon[0] - 1.5) < 1e-6
print('times', len(tt), tt[0], tt[-1], '| grid', len(lat), 'x', len(lon), '| levels', len(lev), flush=True)
z600 = z.sel(pressure_level=600, **{T: tt}).values
c = mtc.detect(z600, u.sel(**{T: tt}).values, v.sel(**{T: tt}).values, q.sel(**{T: tt}).values,
               sp.sel(**{T: tt}).values, lev, lat, lon, tt)
c.to_csv(f'{R}/data/mtc_candidates_{Y}{SUF}.csv', index=False)
print('centres', len(c), '| trackable (xi_m>1e-5)', int(c.trackable.sum()), '| MTC points', int(c.mtc_point.sum()),
      '| LTC points', int(c.ltc_point.sum()), flush=True)
tr = mtc.track(c)
tr.to_csv(f'{R}/data/mtc_tracks_{Y}{SUF}.csv', index=False)
s = tr.groupby('track_id').agg(t0=('time', 'min'), t1=('time', 'max'), lat0=('lat', 'first'), lon0=('lon', 'first'),
                               lat1=('lat', 'last'), lon1=('lon', 'last'), xi_max=('xi_m', 'max'),
                               mtc_days=('n_mtc_days', 'first'), strong_run=('max_strong_run_days', 'first'),
                               is_mtc=('is_mtc', 'first'))
print('tracks > 3 days:', len(s), '| MTC tracks:', int(s.is_mtc.sum()))
pd.set_option('display.width', 200)
print(s.to_string())
