"""MTC inputs for JJAS 1988-2000 from data already on the HPC (no download), in the same format as the CDS files
(data/era5_mtc_1p5/<var>_1p5_<Y>_<MM>.nc) but written to data/era5_mtc_1p5_newstor/.
Source: ERA5 hourly, 27 levels 1000-100 hPa, 0.25 deg, JJAS, 5-40N 65-100E (location: config/paths_local.json, key
ERA5_PL_INDIA_HOURLY, with {var} and {year}); surface pressure hourly 0.25 deg (raw_datasets/ERA5_sp_hourly, 1979-1996).
Steps: every 6th hour (00, 06, 12, 18 UTC); bilinear interpolation onto the CDS 1.5-deg points (lat -10 + 1.5 k,
lon 30 + 1.5 k) that lie inside the source area (5-39.5N, 66-99E).
Differences from the CDS inputs (state when used): smaller area (no 50-65E, no 0-5N, no east of 99E);
interpolated by us instead of by CDS; for 1997-2000 the surface pressure is the JJAS 1988-1996 mean (used only for the
topographic rejection, sp < 600 hPa).
usage: build_mtc_input_newstor.py YEAR [YEAR ...]"""
import sys, os, glob, numpy as np, pandas as pd, xarray as xr
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import paths
OUT = f'{R}/data/era5_mtc_1p5_newstor'; os.makedirs(OUT, exist_ok=True)
SP = '/scratch/deleted_monthly/sagar/raw_datasets/ERA5_sp_hourly'
LAT = np.arange(5.0, 39.5 + 0.01, 1.5)[::-1]     # descending, like the CDS files
LON = np.arange(66.0, 99.0 + 0.01, 1.5)
VARS = {'geopotential': 'z', 'u_component_of_wind': 'u', 'v_component_of_wind': 'v', 'specific_humidity': 'q'}


def sp_year(Y):
    f = [g for g in glob.glob(f'{SP}/sp_*_hourly.nc') if int(g.split('_')[-2].split('-')[0]) <= Y <= int(g.split('_')[-2].split('-')[1])]
    if f:
        s = xr.open_dataset(f[0])['sp'].sel(valid_time=slice(f'{Y}-06-01', f'{Y}-09-30T18'))
        s = s.isel(valid_time=np.isin(pd.DatetimeIndex(s.valid_time.values).hour, [0, 6, 12, 18]))
        return s.interp(latitude=LAT, longitude=LON), 'hourly'
    # 1997-2000: JJAS mean 1988-1996 (topographic mask only), computed once and cached
    cache = f'{OUT}/sp_mean_JJAS_1988_1996.nc'
    if not os.path.exists(cache):
        ms = []
        for g in sorted(glob.glob(f'{SP}/sp_*_hourly.nc')):
            a, b = map(int, g.split('_')[-2].split('-'))
            if a >= 1988:
                s = xr.open_dataset(g)['sp'].sel(latitude=slice(42, 3), longitude=slice(63, 102))
                t = pd.DatetimeIndex(s.valid_time.values)
                ms.append(s.isel(valid_time=np.where(t.month.isin([6, 7, 8, 9]) & np.isin(t.hour, [0, 6, 12, 18]))[0]).mean('valid_time').load())
        xr.concat(ms, 'k').mean('k').interp(latitude=LAT, longitude=LON).to_dataset(name='sp').to_netcdf(cache)
    return xr.open_dataset(cache)['sp'], 'mean 1988-1996'


for Y in map(int, sys.argv[1:]):
    for long, short in VARS.items():
        if all(os.path.exists(f'{OUT}/{long}_1p5_{Y}_{m:02d}.nc') for m in (6, 7, 8, 9)):
            continue
        d = xr.open_dataset(paths.get('ERA5_PL_INDIA_HOURLY').format(var=long, year=Y))[short]
        t = pd.DatetimeIndex(d.valid_time.values)
        d = d.isel(valid_time=np.where(np.isin(t.hour, [0, 6, 12, 18]))[0]).load()
        d = d.interp(latitude=LAT, longitude=LON).astype('float32')
        for m in (6, 7, 8, 9):
            dm = d.sel(valid_time=d.valid_time.dt.month == m)
            dm.to_dataset(name=short).to_netcdf(f'{OUT}/{long}_1p5_{Y}_{m:02d}.nc')
        print(Y, long, 'done', flush=True)
    if not all(os.path.exists(f'{OUT}/surface_pressure_1p5_{Y}_{m:02d}.nc') for m in (6, 7, 8, 9)):
        s, how = sp_year(Y)
        z = xr.open_dataset(f'{OUT}/geopotential_1p5_{Y}_06.nc')     # time axis to copy for the climatological case
        for m in (6, 7, 8, 9):
            tt = xr.open_dataset(f'{OUT}/geopotential_1p5_{Y}_{m:02d}.nc').valid_time
            sm = s.sel(valid_time=tt) if how == 'hourly' else s.expand_dims(valid_time=tt.values)
            sm.astype('float32').to_dataset(name='sp').assign_attrs(source_sp=how).to_netcdf(f'{OUT}/surface_pressure_1p5_{Y}_{m:02d}.nc')
        print(Y, 'surface pressure', how, flush=True)
