"""Daily IVT over the Mahto et al. (2023) domain (40-120E, 15S-40N) from hourly ERA5 vertical-integral water-vapour fluxes.
Daily mean of the eastward and northward components, then IVT = sqrt(qu^2 + qv^2) (Mahto et al. 2023, eq. 1).
usage: build_ivt_daily.py YEAR [YEAR ...]"""
import sys, time, numpy as np, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import paths
D = paths.get('ERA5_HOURLY_IVT_DIR')   # location in config/paths_local.json
OUT = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/ivt_daily'
for y in sys.argv[1:]:
    t0 = time.time(); comp = {}
    for c, v in (('e', 'eastward'), ('n', 'northward')):
        d = xr.open_dataset(f'{D}/vertical_integral_of_{v}_water_vapour_flux/era5-hourly.vertical_integral_of_{v}_water_vapour_flux.{y}.nc')
        tn = [k for k in d.coords if 'time' in k][0]
        x = d[list(d.data_vars)[0]].sel(latitude=slice(40, -15), longitude=slice(40, 120))
        comp[c] = x.resample({tn: '1D'}).mean().load().rename({tn: 'time'})
    ivt = np.sqrt(comp['e'] ** 2 + comp['n'] ** 2).astype('float32')
    xr.Dataset({'ivt': ivt, 'ivte': comp['e'].astype('float32'), 'ivtn': comp['n'].astype('float32')}).to_netcdf(f'{OUT}/ivt_daily_{y}.nc')
    print(y, f'{time.time()-t0:.0f} s', flush=True)
