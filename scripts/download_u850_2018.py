"""24 Nov 2026: the HPC u850 file for 2018 is constant (-1.59 m/s everywhere) from 2018-08-19 06 UTC on (found by the psi check vs the
Vishnu catalogue: median 0.003 % but 95th pct 119 %). Download ERA5 u at 850 hPa, global 0.25 deg, 00/06/12/18 UTC, Jun-Sep 2018
-> data/era5_vishnu_0p25/u_component_of_wind_850_0p25_6h_2018.nc (build_psi850.py uses this local file when it exists)."""
import cdsapi, os
f = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_vishnu_0p25/u_component_of_wind_850_0p25_6h_2018.nc'
cdsapi.Client().retrieve('reanalysis-era5-pressure-levels', {'product_type': ['reanalysis'], 'variable': ['u_component_of_wind'],
    'pressure_level': ['850'], 'year': ['2018'], 'month': ['06', '07', '08', '09'], 'day': [f'{d:02d}' for d in range(1, 32)],
    'time': ['00:00', '06:00', '12:00', '18:00'], 'data_format': 'netcdf', 'download_format': 'unarchived'}, f + '.part')
os.replace(f + '.part', f); print('ALL_DONE', flush=True)
