"""24 Nov 2026: the HPC file used as 'v850 2012' contains 200 hPa wind (pressure_level = 200). Download the correct
ERA5 v at 850 hPa, global 0.25 deg, 00/06/12/18 UTC, Jun-Sep 2012 -> data/era5_vishnu_0p25/v_component_of_wind_850_0p25_6h_2012.nc
(build_psi850.py uses this local file when it exists)."""
import cdsapi, os
f = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_vishnu_0p25/v_component_of_wind_850_0p25_6h_2012.nc'
cdsapi.Client().retrieve('reanalysis-era5-pressure-levels', {'product_type': ['reanalysis'], 'variable': ['v_component_of_wind'],
    'pressure_level': ['850'], 'year': ['2012'], 'month': ['06', '07', '08', '09'], 'day': [f'{d:02d}' for d in range(1, 32)],
    'time': ['00:00', '06:00', '12:00', '18:00'], 'data_format': 'netcdf', 'download_format': 'unarchived'}, f + '.part')
os.replace(f + '.part', f); print('ALL_DONE', flush=True)
