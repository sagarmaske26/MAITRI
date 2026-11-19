"""ERA5 inputs for the Hurley & Boos (2015) LPS tracker, at 0.75 deg (H&B used ERA-Interim 0.7 deg), 6-hourly.
- single levels: mean_sea_level_pressure, 10 m u/v (H&B: MSLP anomaly + surface (10 m) wind speed)
- 850 hPa u, v (-> relative vorticity)
- monthly-mean T850 JJA 1979-2012 (H&B monsoon domain = 5 deg poleward of the JJA T850 maximum, 1979-2012)
usage: download_era5_lps.py YEAR [YEAR ...]   (skips files that already exist)"""
import sys, os, cdsapi
c = cdsapi.Client()
out = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india/data/era5_lps_0p75'
area = [50, 20, -20, 160]
common = {'product_type': ['reanalysis'], 'day': [f'{d:02d}' for d in range(1, 32)],
          'time': ['00:00', '06:00', '12:00', '18:00'], 'area': area, 'grid': [0.75, 0.75],
          'data_format': 'netcdf', 'download_format': 'unarchived'}
def get(ds, req, f):
    if os.path.exists(f) and os.path.getsize(f) > 1e6:
        return
    c.retrieve(ds, req, f + '.part'); os.replace(f + '.part', f); print('done', os.path.basename(f), flush=True)
import glob as _g
for Y in sys.argv[1:]:
    common['year'] = [Y]
    if not _g.glob(f'{out}/sfc_{Y}_0*.nc') and not _g.glob(f'{out}/uv850_{Y}_0*.nc') and not _g.glob(f'{out}/*_{Y}_1*.nc'):
        # season mode (18 Nov): one request per dataset and year -> far fewer CDS queue waits
        get('reanalysis-era5-single-levels', dict(common, month=['05', '06', '07', '08', '09', '10'],
            variable=['mean_sea_level_pressure', '10m_u_component_of_wind', '10m_v_component_of_wind']), f'{out}/sfc_{Y}_season.nc')
        get('reanalysis-era5-pressure-levels', dict(common, month=['05', '06', '07', '08', '09', '10'], pressure_level=['850'],
            variable=['u_component_of_wind', 'v_component_of_wind']), f'{out}/uv850_{Y}_season.nc')
        continue
    for mon in ('05', '06', '07', '08', '09', '10'):
        get('reanalysis-era5-single-levels', dict(common, month=[mon],
            variable=['mean_sea_level_pressure', '10m_u_component_of_wind', '10m_v_component_of_wind']), f'{out}/sfc_{Y}_{mon}.nc')
        get('reanalysis-era5-pressure-levels', dict(common, month=[mon], pressure_level=['850'],
            variable=['u_component_of_wind', 'v_component_of_wind']), f'{out}/uv850_{Y}_{mon}.nc')
clim = f'{out}/t850_monthly_JJA_1979_2012.nc'
if not os.path.exists(clim):
    c.retrieve('reanalysis-era5-pressure-levels-monthly-means', {
        'product_type': ['monthly_averaged_reanalysis'], 'variable': ['temperature'], 'pressure_level': ['850'],
        'year': [str(y) for y in range(1979, 2013)], 'month': ['06', '07', '08'], 'time': ['00:00'],
        'grid': [0.75, 0.75], 'data_format': 'netcdf', 'download_format': 'unarchived'}, clim)
    print('t850 clim', flush=True)
