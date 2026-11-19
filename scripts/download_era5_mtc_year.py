"""ERA5 inputs for the MTC detector (Kushwaha et al. 2021, 2023) for any year, Jun-Sep, skipping files that exist.
Same settings as download_era5_mtc.py / download_era5_sp_1p5.py (27 levels 1000-100 hPa, 6-hourly, 1.5 deg,
10S-45N, 30-150E) plus surface pressure for the topographic check.
usage: download_era5_mtc_year.py YEAR [YEAR ...]   (one CDS request per variable and month)"""
import sys, os, cdsapi
c = cdsapi.Client()
LEV = ['1000','975','950','925','900','875','850','825','800','775','750','700','650','600','550','500','450','400',
       '350','300','250','225','200','175','150','125','100']
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_mtc_1p5'
base = {'product_type': ['reanalysis'], 'day': [f'{d:02d}' for d in range(1, 32)],
        'time': ['00:00', '06:00', '12:00', '18:00'], 'area': [45, 30, -10, 150], 'grid': [1.5, 1.5],
        'data_format': 'netcdf', 'download_format': 'unarchived'}
import glob
for Y in sys.argv[1:]:
    # 19 Nov 2026: monthly requests only (season-mode requests were refused by CDS: 'cost limits exceeded')
    for mon in ('06', '07', '08', '09'):
        for var in ('geopotential', 'u_component_of_wind', 'v_component_of_wind', 'specific_humidity'):
            f = f'{out}/{var}_1p5_{Y}_{mon}.nc'
            if os.path.exists(f) and os.path.getsize(f) > 1e6:
                continue
            c.retrieve('reanalysis-era5-pressure-levels', dict(base, variable=[var], pressure_level=LEV, year=[Y], month=[mon]), f + '.part')
            os.replace(f + '.part', f); print('done', var, Y, mon, flush=True)
        f = f'{out}/surface_pressure_1p5_{Y}_{mon}.nc'
        if not (os.path.exists(f) and os.path.getsize(f) > 1e5):
            c.retrieve('reanalysis-era5-single-levels', dict(base, variable=['surface_pressure'], year=[Y], month=[mon]), f + '.part')
            os.replace(f + '.part', f); print('done sp', Y, mon, flush=True)
