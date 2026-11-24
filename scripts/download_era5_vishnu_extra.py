"""Extra ERA5 inputs for the Vishnu et al. (2020) LPS tracker that are not on the HPC (checked 23 Nov 2026 in the
HPC data map): 10 m wind (u10, v10; for the low/depression split, max wind within 3 deg) and 6-hourly surface
pressure (to set 850 hPa winds below the ground to zero before computing the streamfunction, Vishnu 2020 App. A);
plus 850 hPa relative humidity only for months missing on the HPC (Jun-Sep 2018).
Global, 0.25 deg (same grid as the ERA5 data Vishnu tracked), 6-hourly (00/06/12/18 UTC, as trained), Jun-Sep.
23 Nov 2026: ONE request per year for u10+v10+sp, Jun-Sep (each CDS request waited 25-30 min in the queue; 12 requests
per year were too slow). The yearly file is then split into the per-variable, per-month files the other scripts read:
  data/era5_vishnu_0p25/{10m_u_component_of_wind,10m_v_component_of_wind,surface_pressure}_0p25_6h_{Y}_{MM}.nc
usage: download_era5_vishnu_extra.py YEAR [YEAR ...]   (skips years whose 12 monthly files already exist)"""
import sys, os, cdsapi, xarray as xr
c = cdsapi.Client()
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_vishnu_0p25'
os.makedirs(out, exist_ok=True)
MONTHS = ('06', '07', '08', '09')
VARS = {'10m_u_component_of_wind': 'u10', '10m_v_component_of_wind': 'v10', 'surface_pressure': 'sp'}
base = {'product_type': ['reanalysis'], 'day': [f'{d:02d}' for d in range(1, 32)],
        'time': ['00:00', '06:00', '12:00', '18:00'], 'data_format': 'netcdf', 'download_format': 'unarchived'}
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from moaap_india import paths
RH_HPC = paths.get('ERA5_RH850_HOURLY_GLOBAL_0P25')
ok = lambda f: os.path.exists(f) and os.path.getsize(f) > 1e6
for Y in sys.argv[1:]:
    # 850 hPa relative humidity only for months NOT on the HPC (one request for the missing months)
    miss = [m for m in MONTHS if not os.path.exists(RH_HPC.format(year=Y, month=m))
            and not ok(f'{out}/relative_humidity_850_0p25_6h_{Y}_{m}.nc')]
    if miss:
        f = f'{out}/relative_humidity_850_0p25_6h_{Y}_JJAS.nc'
        c.retrieve('reanalysis-era5-pressure-levels', dict(base, variable=['relative_humidity'], pressure_level=['850'],
                                                           year=[Y], month=miss), f + '.part')
        os.replace(f + '.part', f)
        d = xr.open_dataset(f); tn = [x for x in d.dims if 'time' in x][0]
        for m in miss:
            d.sel({tn: d[tn].dt.month == int(m)}).to_netcdf(f'{out}/relative_humidity_850_0p25_6h_{Y}_{m}.nc', encoding={'r': {'zlib': True, 'complevel': 1}})
        d.close(); os.remove(f)
        print('done relative_humidity 850', Y, miss, flush=True)
    targets = [f'{out}/{v}_0p25_6h_{Y}_{m}.nc' for v in VARS for m in MONTHS]
    if all(ok(f) for f in targets):
        continue
    f = f'{out}/single_levels_0p25_6h_{Y}_JJAS.nc'
    if not ok(f):
        c.retrieve('reanalysis-era5-single-levels', dict(base, variable=list(VARS), year=[Y], month=list(MONTHS)), f + '.part')
        os.replace(f + '.part', f)
    d = xr.open_dataset(f); tn = [x for x in d.dims if 'time' in x][0]
    for v, short in VARS.items():
        for m in MONTHS:
            g = f'{out}/{v}_0p25_6h_{Y}_{m}.nc'
            if not ok(g):
                d[[short]].sel({tn: d[tn].dt.month == int(m)}).to_netcdf(g + '.part', encoding={short: {'zlib': True, 'complevel': 1}}); os.replace(g + '.part', g)
    d.close(); os.remove(f)
    print('done', Y, 'u10 v10 sp Jun-Sep', flush=True)
print('ALL_DONE', flush=True)
