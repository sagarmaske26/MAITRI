"""ERA5 600 hPa geopotential, 6-hourly, Jun-Jul 2006, 40S-45N 20-140E (needed for the Kushwaha et al. MTC detector)."""
import cdsapi
c = cdsapi.Client()
for mon in ('06', '07'):
    c.retrieve('reanalysis-era5-pressure-levels', {
        'product_type': ['reanalysis'], 'variable': ['geopotential'], 'pressure_level': ['600'],
        'year': ['2006'], 'month': [mon], 'day': [f'{d:02d}' for d in range(1, 32)],
        'time': ['00:00', '06:00', '12:00', '18:00'], 'area': [45, 20, -40, 140], 'grid': [0.5, 0.5],
        'data_format': 'netcdf', 'download_format': 'unarchived'},
        f'/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_z600/z600_2006_{mon}.nc')
    print('done', mon, flush=True)
