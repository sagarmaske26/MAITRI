"""Step 2 prep for the Vishnu et al. (2020) LPS tracker: write the TempestExtremes input files for one JJAS season,
all on the ERA5 0.25 deg global grid (lat 90 -> -90, lon 0 -> 359.75) and the same 6-hourly times (00/06/12/18 UTC):
  psi.nc   PSI  850 hPa streamfunction (m2/s)          from scripts/build_psi850.py (verified vs the Vishnu catalogue)
  msl.nc   msl  mean sea level pressure (Pa)            ERA5 hourly (HPC)
  rh850.nc RH   850 hPa relative humidity (%)            ERA5 hourly (HPC)
  uv10.nc  u10, v10  10 m wind (m/s)                     ERA5 6-hourly, downloaded (scripts/download_era5_vishnu_extra.py)
  zs.nc    zs   surface geopotential (m2/s2), no time   ERA5 invariant (HPC)
  lsm.nc   lsm  land-sea mask (0-1), no time            ERA5 invariant (HPC)
Names follow Vishnu's Run_tempest_lps.sh. Dimension names: time, lat, lon (TempestExtremes defaults).
Stops if any field has missing values or a time is missing (nothing is filled).
usage: prep_tempest_inputs.py YEAR"""
import sys, os, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from moaap_india import paths

Y = int(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DD = f'{ROOT}/data/era5_vishnu_0p25'
OUT = f'{DD}/te_{Y}'
os.makedirs(OUT, exist_ok=True)

psi = xr.open_dataset(f'{DD}/psi850_6h_{Y}.nc')['psi']
TIMES = pd.DatetimeIndex(psi.time.values)
LAT, LON = psi.latitude.values, psi.longitude.values


def tidy(da):
    tn = [c for c in da.dims if 'time' in c]
    if tn:
        da = da.rename({tn[0]: 'time'})
    for c in ('pressure_level', 'level'):
        if c in da.dims:
            da = da.sel({c: 850})
    da = da.drop_vars([c for c in da.coords if c not in da.dims])
    return da


def on_times(da):
    da = da.sel(time=da.time.dt.hour % 6 == 0)
    da = da.sel(time=TIMES)                       # KeyError if any time is missing
    return da


def write(name, ds, has_time=True):
    for v in ds.data_vars:
        x = ds[v].values
        if np.isnan(x).any():
            sys.exit(f'STOP: missing values in {name}:{v}')
        if has_time:                       # 24 Nov 2026: HPC msl 2010 and u850 2018 files contain constant (corrupted) maps
            st = x.reshape(x.shape[0], -1)[:, ::97].std(axis=1)
            if (st < 1e-3).any():
                sys.exit(f'STOP: constant (corrupted) map in {name}:{v} at {int((st < 1e-3).sum())} time steps')
        assert np.array_equal(ds['latitude'].values, LAT) and np.array_equal(ds['longitude'].values, LON), f'grid differs in {name}'
    ds = ds.rename({'latitude': 'lat', 'longitude': 'lon'})
    ds = ds.transpose(*(('time', 'lat', 'lon') if has_time else ('lat', 'lon')))   # some ERA5 files store (lon, lat, time)
    ds['lat'].attrs = {'units': 'degrees_north', 'long_name': 'latitude'}
    ds['lon'].attrs = {'units': 'degrees_east', 'long_name': 'longitude'}
    enc = {v: {'dtype': 'float32', 'zlib': True, 'complevel': 1} for v in ds.data_vars}
    if has_time:
        enc['time'] = {'units': f'hours since {Y}-01-01 00:00:00', 'calendar': 'standard', 'dtype': 'float64'}
    f = f'{OUT}/{name}'
    ds.to_netcdf(f + '.part', encoding=enc, unlimited_dims=['time'] if has_time else None)
    os.replace(f + '.part', f)
    print('wrote', f, dict(ds.sizes), flush=True)


write('psi.nc', psi.to_dataset(name='PSI'))
mloc = f'{DD}/mean_sea_level_pressure_0p25_6h_{Y}.nc'   # local replacement where the HPC file is corrupted (2010, 24 Nov 2026)
write('msl.nc', on_times(tidy(xr.open_dataset(mloc if os.path.exists(mloc) else paths.get('ERA5_MSL_HOURLY_GLOBAL_0P25', Y))['msl'])).to_dataset(name='msl'))
rh_tmpl = paths.get('ERA5_RH850_HOURLY_GLOBAL_0P25')
def rh_file(m):   # HPC hourly file if present, else our 6-hourly download (scripts/download_era5_vishnu_extra.py)
    f = rh_tmpl.format(year=Y, month=f'{m:02d}')
    return f if os.path.exists(f) else f'{DD}/relative_humidity_850_0p25_6h_{Y}_{m:02d}.nc'
rh = xr.concat([tidy(xr.open_dataset(rh_file(m))['r']).pipe(lambda d: d.sel(time=d.time.dt.hour % 6 == 0))
                for m in (6, 7, 8, 9)], dim='time')
write('rh850.nc', rh.sel(time=TIMES).to_dataset(name='RH'))
uv = {}
for var, short in (('10m_u_component_of_wind', 'u10'), ('10m_v_component_of_wind', 'v10')):
    uv[short] = xr.concat([tidy(xr.open_dataset(f'{DD}/{var}_0p25_6h_{Y}_{m:02d}.nc')[short]) for m in (6, 7, 8, 9)], dim='time').sel(time=TIMES)
write('uv10.nc', xr.Dataset(uv))
zs = tidy(xr.open_dataset(paths.get('ERA5_SURFACE_GEOPOTENTIAL_0P25'))['z'])
zs = zs.isel(time=0) if 'time' in zs.dims else zs
write('zs.nc', zs.to_dataset(name='zs'), has_time=False)
lsm = tidy(xr.open_dataset(paths.get('ERA5_LSM_0P25'))['lsm'])
lsm = lsm.isel(time=0) if 'time' in lsm.dims else lsm
write('lsm.nc', lsm.to_dataset(name='lsm'), has_time=False)
print('ALL_DONE', flush=True)
