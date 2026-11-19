"""ERA5 surface pressure, 6-hourly, Jun-Jul 2006, 1.5 deg, same area as download_era5_mtc.py.
Needed for the 'topographic' rejection of Kushwaha et al. (2021, footnote 1): MERRA-2 has missing values where a
pressure level is below ground; ERA5 extrapolates there, so 'missing at 600 hPa' is reproduced as surface pressure < 600 hPa."""
import cdsapi
c = cdsapi.Client()
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_mtc_1p5'
for mon in ('06', '07'):
    c.retrieve('reanalysis-era5-single-levels', {
        'product_type': ['reanalysis'], 'variable': ['surface_pressure'], 'year': ['2006'], 'month': [mon],
        'day': [f'{d:02d}' for d in range(1, 32)], 'time': ['00:00', '06:00', '12:00', '18:00'],
        'area': [45, 30, -10, 150], 'grid': [1.5, 1.5], 'data_format': 'netcdf', 'download_format': 'unarchived'},
        f'{out}/surface_pressure_1p5_2006_{mon}.nc')
    print('done sp', mon, flush=True)
