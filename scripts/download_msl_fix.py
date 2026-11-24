"""24 Nov 2026: HPC ERA5 MSL files found constant (corrupted) -> download ERA5 mean sea level pressure, global 0.25 deg, 00/06/12/18 UTC,
Jun-Sep, for the given years -> data/era5_vishnu_0p25/mean_sea_level_pressure_0p25_6h_YEAR.nc (prep_tempest_inputs.py uses it if present).
usage: download_msl_fix.py YEAR [YEAR ...]"""
import cdsapi, os, sys
c = cdsapi.Client()
for Y in sys.argv[1:]:
    f = f'/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_vishnu_0p25/mean_sea_level_pressure_0p25_6h_{Y}.nc'
    if os.path.exists(f):
        continue
    c.retrieve('reanalysis-era5-single-levels', {'product_type': ['reanalysis'], 'variable': ['mean_sea_level_pressure'], 'year': [Y],
               'month': ['06', '07', '08', '09'], 'day': [f'{d:02d}' for d in range(1, 32)], 'time': ['00:00', '06:00', '12:00', '18:00'],
               'data_format': 'netcdf', 'download_format': 'unarchived'}, f + '.part')
    os.replace(f + '.part', f); print('done msl', Y, flush=True)
print('ALL_DONE', flush=True)
