"""Global ERA5 850 hPa u, v (0.75 deg, 6-hourly, Jun-Sep) for the T42 vorticity (scripts/build_vort_t42.py) in years
without preprocessed global MOAAP input (before 2001). One CDS request per year. usage: download_era5_uv850_global.py YEAR [YEAR ...]"""
import sys, os, cdsapi
c = cdsapi.Client()
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_uv850_global_0p75'
os.makedirs(out, exist_ok=True)
for Y in sys.argv[1:]:
    f = f'{out}/uv850_global_{Y}.nc'
    if os.path.exists(f) and os.path.getsize(f) > 1e8:
        continue
    c.retrieve('reanalysis-era5-pressure-levels', {
        'product_type': ['reanalysis'], 'variable': ['u_component_of_wind', 'v_component_of_wind'], 'pressure_level': ['850'],
        'year': [Y], 'month': ['06', '07', '08', '09'], 'day': [f'{d:02d}' for d in range(1, 32)],
        'time': ['00:00', '06:00', '12:00', '18:00'], 'grid': [0.75, 0.75],
        'data_format': 'netcdf', 'download_format': 'unarchived'}, f + '.part')
    os.replace(f + '.part', f); print('done', Y, flush=True)
