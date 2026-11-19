"""ERA5 surface geopotential (invariant) at 0.75 deg for the orography filter of Vishnu et al. (2020)."""
import cdsapi
cdsapi.Client().retrieve('reanalysis-era5-single-levels', {
    'product_type': ['reanalysis'], 'variable': ['geopotential'], 'year': ['2006'], 'month': ['06'], 'day': ['01'],
    'time': ['00:00'], 'area': [50, 20, -20, 160], 'grid': [0.75, 0.75], 'data_format': 'netcdf', 'download_format': 'unarchived'},
    '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_lps_0p75/orography_zs.nc')
print('orography done')
