"""ERA5 pressure levels for the MTC detector, as in Kushwaha et al. (2021, 2023):
all 27 ERA5 levels 1000-100 hPa (2021: 25 levels 1000-100 hPa; 2023: ERA5 1000-100 hPa), 6-hourly (2023),
interpolated to a 1.5 deg lat-lon grid (2021 section 2; 2023 section 2, 'interpolated data on 1.5 degrees').
Variables: geopotential, u, v, specific humidity. Jun-Jul 2006, 10S-45N, 30-150E (covers the 2021 South Asia
tracking domain 0-30N, 50-140E)."""
import sys, cdsapi
c = cdsapi.Client()
LEV = ['1000','975','950','925','900','875','850','825','800','775','750','700','650','600','550','500','450','400',
       '350','300','250','225','200','175','150','125','100']
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_mtc_1p5'
var = sys.argv[1]          # one variable per process (CDS cost limit: one request per variable and month)
for mon in ('06', '07'):
    c.retrieve('reanalysis-era5-pressure-levels', {
        'product_type': ['reanalysis'],
        'variable': [var],
        'pressure_level': LEV, 'year': ['2006'], 'month': [mon], 'day': [f'{d:02d}' for d in range(1, 32)],
        'time': ['00:00', '06:00', '12:00', '18:00'], 'area': [45, 30, -10, 150], 'grid': [1.5, 1.5],
        'data_format': 'netcdf', 'download_format': 'unarchived'}, f'{out}/{var}_1p5_2006_{mon}.nc')
    print('done', var, mon, flush=True)
