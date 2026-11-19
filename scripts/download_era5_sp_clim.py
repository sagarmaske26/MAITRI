"""Monthly-mean surface pressure JJA 1979-2012 at 0.75 deg: masks where the summer-mean 850 hPa surface is below ground
(Hurley & Boos 2015, Fig. 1 caption) before locating the JJA T850 maximum."""
import cdsapi
cdsapi.Client().retrieve('reanalysis-era5-single-levels-monthly-means', {
    'product_type': ['monthly_averaged_reanalysis'], 'variable': ['surface_pressure'],
    'year': [str(y) for y in range(1979, 2013)], 'month': ['06', '07', '08'], 'time': ['00:00'],
    'grid': [0.75, 0.75], 'data_format': 'netcdf', 'download_format': 'unarchived'},
    '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_lps_0p75/sp_monthly_JJA_1979_2012.nc')
print('sp clim done', flush=True)
