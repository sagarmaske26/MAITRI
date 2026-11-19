"""Detect and track MTCs (Kushwaha et al. 2021/2023 criteria) for Jun-Jul 2006 from ERA5 6-hourly 0.5 deg.
Outputs data/mtc_candidates_2006.csv and data/mtc_tracks_2006.csv."""
import sys, glob, numpy as np, pandas as pd, xarray as xr
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import mtc
E = '/scratch/deleted_monthly/sagar/raw_datasets/ERA5_traj_6h'
BOX = dict(latitude=slice(40, -2), longitude=slice(44, 106))
cands = []
for mon in ('06', '07'):
    z = xr.open_dataset(f'{R}/data/era5_z600/z600_2006_{mon}.nc')
    zv = z['z'].squeeze(drop=True).sel(**BOX)
    tname = 'valid_time' if 'valid_time' in zv.dims else 'time'
    u = xr.open_dataset(f'{E}/u/u_2006_{mon}.nc')['u'].sel(**BOX)
    v = xr.open_dataset(f'{E}/v/v_2006_{mon}.nc')['v'].sel(**BOX)
    q = xr.open_dataset(f'{E}/q/q_2006_{mon}.nc')['q'].sel(**BOX)
    tt = np.intersect1d(zv[tname].values, u.valid_time.values)
    zv, u, v, q = zv.sel({tname: tt}).load(), u.sel(valid_time=tt).load(), v.sel(valid_time=tt).load(), q.sel(valid_time=tt).load()
    assert np.allclose(zv.latitude, u.latitude) and np.allclose(zv.longitude, u.longitude), 'grid mismatch'
    lat, lon = u.latitude.values, u.longitude.values
    print(mon, 'steps', len(tt), 'grid', len(lat), len(lon), flush=True)
    cands.append(mtc.detect(zv.values, u, v, q, lat, lon, pd.DatetimeIndex(tt)))
c = pd.concat(cands, ignore_index=True)
c.to_csv(f'{R}/data/mtc_candidates_2006.csv', index=False)
print('candidates', len(c), '| strong (xi_m>1e-5)', int(c.strong.sum()), '| full MTC structure', int(c.mtc_structure.sum()), flush=True)
tr = mtc.track(c)
tr.to_csv(f'{R}/data/mtc_tracks_2006.csv', index=False)
s = tr.groupby('track_id').agg(t0=('time', 'min'), t1=('time', 'max'), lat0=('lat', 'first'), lon0=('lon', 'first'),
                               lat1=('lat', 'last'), lon1=('lon', 'last'), xi_max=('xi_m', 'max'), run=('max_mtc_run', 'first'), is_mtc=('is_mtc', 'first'))
print('tracks > 3 days:', len(s), '| MTC tracks:', int(s.is_mtc.sum()))
print(s[s.is_mtc].to_string())
