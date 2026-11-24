"""Step 1 of the Vishnu et al. (2020) LPS tracker: 850 hPa streamfunction (psi) from ERA5 winds.

Method (written down because Vishnu et al. 2020 do not name their software; see
sagar/literature_review/LPS/notes/Streamfunction_computation.md):
  * ERA5 u, v at 850 hPa, global 0.25 deg, 6-hourly (00/06/12/18 UTC) Jun-Sep -- the grid and time step of the paper's ERA5
    run (hourly there; 6-hourly here as the algorithm was trained on 6-hourly data).
  * Below-ground winds set to 0 where surface pressure < 850 hPa (Vishnu et al. 2020, Appendix A: reanalysis winds
    extrapolated beneath the surface are replaced by zero before inverting; after Morse & Feshbach 1953).
  * psi from the horizontal wind on the whole sphere by spherical-harmonic inversion: windspharm (Dawson 2016,
    J. Open Res. Softw. 4:e31), regular lat-lon grid incl. poles, no truncation. The global-mean psi is 0 by construction.
  * No missing values are allowed (windspharm requirement): the script stops if any NaN is found, it never fills them.
usage: build_psi850.py YEAR [--nomask]     (--nomask: skip the below-ground step, for comparison only)
output: data/era5_vishnu_0p25/psi850_6h_{YEAR}.nc  (or ..._nomask.nc), float32, latitude 90 -> -90, longitude 0 -> 359.75"""
import sys, os, time
import numpy as np, xarray as xr
from windspharm.standard import VectorWind
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from moaap_india import paths

Y = int(sys.argv[1]); MASK = '--nomask' not in sys.argv
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DD = f'{ROOT}/data/era5_vishnu_0p25'
OUT = f'{DD}/psi850_6h_{Y}{"" if MASK else "_nomask"}.nc'
BATCH = 20          # time steps per windspharm call (memory); batches run in parallel


def six_hourly(da):
    tn = [c for c in da.dims if 'time' in c][0]
    da = da.rename({tn: 'time'})
    t = da['time'].dt
    return da.sel(time=(t.month >= 6) & (t.month <= 9) & (t.hour % 6 == 0))


def squeeze_level(da):
    for c in ('pressure_level', 'level'):
        if c in da.dims:
            da = da.sel({c: 850})
    for c in ('pressure_level', 'level', 'expver', 'number'):
        if c in da.coords:
            da = da.drop_vars(c)
    return da


def open_inputs():
    """Open u, v (and sp) lazily; called once in the main process and once inside each worker (no shared file handles)."""
    uloc = f'{DD}/u_component_of_wind_850_0p25_6h_{Y}.nc'   # local replacement (HPC 2018 u850 file constant after 19 Aug, 24 Nov 2026)
    u = six_hourly(squeeze_level(xr.open_dataset(uloc if os.path.exists(uloc) else paths.get('ERA5_U850_HOURLY_GLOBAL_0P25', Y))['u']))
    vloc = f'{DD}/v_component_of_wind_850_0p25_6h_{Y}.nc'   # local replacement (HPC 2012 v850 file holds 200 hPa, 24 Nov 2026)
    v = six_hourly(squeeze_level(xr.open_dataset(vloc if os.path.exists(vloc) else paths.get('ERA5_V850_HOURLY_GLOBAL_0P25', Y))['v']))
    u, v = xr.align(u, v, join='exact')
    sp = None
    if MASK:
        sp = xr.concat([six_hourly(squeeze_level(xr.open_dataset(f'{DD}/surface_pressure_0p25_6h_{Y}_{m:02d}.nc')['sp']))
                        for m in (6, 7, 8, 9)], dim='time')
        sp = sp.sel(time=u.time)          # fails loudly if any time is missing
        assert np.array_equal(sp['latitude'].values, u['latitude'].values)
    return u, v, sp


u, v, sp = open_inputs()
lat = u['latitude'].values
assert lat[0] == 90 and lat[-1] == -90 and len(lat) == 721 and u.sizes['longitude'] == 1440, 'expected ERA5 0.25 global grid N->S'
nt = u.sizes['time']
print(f'{Y}: {nt} six-hourly steps {str(u.time.values[0])[:13]} .. {str(u.time.values[-1])[:13]}; below-ground mask: {MASK}', flush=True)
TIMES, LON = u.time.values, u['longitude'].values
u.close(); v.close()
if sp is not None:
    sp.close()
del u, v, sp

def one_batch(ab):
    """psi for time steps a..b-1 (identical maths for every batch; batches only run in parallel)."""
    a, b = ab
    u, v, sp = open_inputs()          # own file handles in this worker
    U = u.isel(time=slice(a, b)).values.astype(np.float64)
    V = v.isel(time=slice(a, b)).values.astype(np.float64)
    if np.isnan(U).any() or np.isnan(V).any():
        bad = [str(x)[:13] for x in u.time.values[a:b][np.isnan(U).any(axis=(1, 2)) | np.isnan(V).any(axis=(1, 2))]]
        return a, b, None, f'missing values in u/v at {bad[:5]} ({len(bad)} steps)'
    const = (U.std(axis=(1, 2)) < 1e-3) | (V.std(axis=(1, 2)) < 1e-3)     # corrupted maps (e.g. HPC u850 2018 after 19 Aug)
    if const.any():
        return a, b, None, f'constant (corrupted) u/v map at {[str(x)[:13] for x in u.time.values[a:b][const]][:5]} ({int(const.sum())} steps)'
    nm = np.zeros(b - a, dtype=np.int64)
    if MASK:
        below = sp.isel(time=slice(a, b)).values < 85000.0
        U[below] = 0.0; V[below] = 0.0
        nm = below.sum(axis=(1, 2))
    # windspharm.standard wants (lat, lon, time)
    w = VectorWind(np.moveaxis(U, 0, -1), np.moveaxis(V, 0, -1), gridtype='regular')
    return a, b, (np.moveaxis(w.streamfunction(), -1, 0).astype(np.float32), nm), None


psi = np.empty((nt, 721, 1440), dtype=np.float32)
nmask = np.zeros(nt, dtype=np.int64)
t0 = time.time()
from multiprocessing import get_context
NPROC = int(os.environ.get('PSI_NPROC', 12))
with get_context('fork').Pool(NPROC) as pool:
    for a, b, res, err in pool.imap_unordered(one_batch, [(a, min(a + BATCH, nt)) for a in range(0, nt, BATCH)]):
        if err:
            pool.terminate()
            sys.exit(f'STOP: {err} - not filling them; check the input files')
        psi[a:b], nmask[a:b] = res
        print(f'  steps {a}-{b-1} done ({time.time()-t0:.0f} s)', flush=True)

ds = xr.Dataset({'psi': (('time', 'latitude', 'longitude'), psi,
                         {'units': 'm2 s-1', 'long_name': 'streamfunction of the 850 hPa horizontal wind'})},
                coords={'time': TIMES, 'latitude': lat, 'longitude': LON})
ds.attrs = {'method': 'windspharm.standard.VectorWind(u850, v850, gridtype=regular).streamfunction(); no truncation',
            'below_ground': 'u=v=0 where ERA5 surface pressure < 85000 Pa (Vishnu et al. 2020, Appendix A)' if MASK else 'none (comparison run)',
            'source': 'ERA5 0.25 deg; 00/06/12/18 UTC; Jun-Sep', 'script': 'scripts/build_psi850.py'}
if MASK:
    ds['n_below_ground'] = ('time', nmask, {'long_name': 'number of grid points with u=v set to 0'})
enc = {'psi': {'zlib': True, 'complevel': 1, 'chunksizes': (1, 721, 1440)}}
ds.to_netcdf(OUT + '.part', encoding=enc); os.replace(OUT + '.part', OUT)
print('WROTE', OUT, f'psi range {psi.min():.3e} .. {psi.max():.3e}', flush=True)
