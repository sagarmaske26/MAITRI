"""850 hPa relative vorticity truncated to T42, as used by the TRACK program [Thorncroft & Hodges 2001: "A spectral
resolution of T42 was used"; Hodges 1999: reducing the resolution from T106 to T42 removes clutter; Vishnu et al.
2020 p. 2: TRACK "requires degrading the underlying data set to T42"].

Input  : preprocessed ERA5 MOAAP input (hourly global 0.25 deg U850/V850, JJAS; config/paths_local.json, key MOAAP_INPUT),
         or, for years without it, our own global download (scripts/download_era5_uv850_global.py)
Steps  : every 6 h (00/06/12/18 UTC): vorticity on the global 0.25 deg grid (same finite-difference formula as
         lps_hb.relative_vorticity); spherical-harmonic expansion (pyshtools, Driscoll-Healy 720 x 1440, south-pole
         row dropped); triangular truncation at total wavenumber 42; synthesis; values sampled on our 0.75 deg
         analysis grid (20S-49.75N, 20-159.5E, same points as data/era5_lps_0p75).
Output : data/vort850_t42/vort850_t42_<Y>.nc
usage  : build_vort_t42.py YEAR"""
import sys, os, numpy as np, xarray as xr, pyshtools as pysh

Y = sys.argv[1]
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
sys.path.insert(0, R)
from moaap_india import paths
src = paths.get('MOAAP_INPUT', Y)
os.makedirs(f'{R}/data/vort850_t42', exist_ok=True)
out = f'{R}/data/vort850_t42/vort850_t42_{Y}.nc'
LMAX_T = 42
A = 6.371e6

ALT = f'{R}/data/era5_uv850_global_0p75/uv850_global_{Y}.nc'   # before 2001: our own global download
use_alt = not os.path.exists(src)
if use_alt:
    src = ALT
    ds = xr.open_dataset(src)
    ds = ds.rename({k: v for k, v in {'valid_time': 'time', 'latitude': 'lat', 'longitude': 'lon', 'u': 'U850', 'v': 'V850'}.items() if k in ds.variables or k in ds.dims})
    if 'pressure_level' in ds.dims:
        ds = ds.squeeze('pressure_level', drop=True)
    lat = ds.lat.values; lon = ds.lon.values
else:
    ds = xr.open_dataset(src)
    lat = ds.lat.values[:, 0]; lon = ds.lon.values[0, :]
t = ds.time.values
idx = np.where(np.isin(t.astype('datetime64[h]').astype(int) % 24, [0, 6, 12, 18]))[0]
_, first = np.unique(t[idx], return_index=True); idx = idx[np.sort(first)]   # some source files repeat a time stamp (2011): keep the first
if lat[0] < lat[-1]:
    raise SystemExit('expected latitude 90 -> -90')
roll = int(np.argmin(np.abs(lon % 360)))       # reorder longitudes to start at 0
lon0 = np.roll(lon, -roll) % 360
phi = np.deg2rad(lat); lam = np.deg2rad(lon0)
coslat = np.cos(phi)[:, None]
NDH = len(lat) - 1                             # Driscoll-Healy rows (south pole row dropped)
assert len(lon0) == 2 * NDH, (len(lat), len(lon0))

# target 0.75 deg analysis grid (same points as data/era5_lps_0p75); T42 field synthesised on a 0.25 deg DH grid
ref = xr.open_dataset(sorted(__import__('glob').glob(f'{R}/data/era5_lps_0p75/uv850_*_06.nc'))[0])
tlat, tlon = ref.latitude.values, ref.longitude.values
glat = 90 - 0.25 * np.arange(720); glon = 0.25 * np.arange(1440)
iy = np.array([np.argmin(np.abs(glat - a)) for a in tlat]); ix = np.array([np.argmin(np.abs(glon - b)) for b in tlon])
assert np.allclose(glat[iy], tlat) and np.allclose(glon[ix], tlon)


def vort_t42(u, v):
    with np.errstate(divide='ignore', invalid='ignore'):
        z = (np.gradient(v, lam, axis=1) - np.gradient(u * coslat, phi, axis=0)) / (A * coslat)
    z[0, :] = z[1, :].mean(); z[-1, :] = z[-2, :].mean()   # poles: zonal mean of the next row
    cilm = pysh.expand.SHExpandDH(z[:NDH, :], sampling=2)
    full = np.zeros((2, 360, 360)); full[:, :LMAX_T + 1, :LMAX_T + 1] = cilm[:, :LMAX_T + 1, :LMAX_T + 1]   # triangular T42
    return pysh.expand.MakeGridDH(full, sampling=2)[np.ix_(iy, ix)], z


res = np.empty((len(idx), len(tlat), len(tlon)), 'float32')
CH = 293 if not use_alt else len(t)            # MOAAP input file: read whole 293-h chunks once
n = 0
for c0 in range(0, len(t), CH):
    sel = idx[(idx >= c0) & (idx < c0 + CH)]
    if len(sel) == 0:
        continue
    U = ds.U850.isel(time=slice(c0, c0 + CH)).values[sel - c0]
    V = ds.V850.isel(time=slice(c0, c0 + CH)).values[sel - c0]
    for m, k in enumerate(sel):
        res[n], z = vort_t42(np.roll(U[m].astype('float64'), -roll, axis=1), np.roll(V[m].astype('float64'), -roll, axis=1))
        if n % 80 == 0:
            print(Y, str(t[k])[:13], f'max T42 {res[n].max():.2e}', flush=True)
        n += 1
    del U, V
assert n == len(idx)

xr.Dataset({'vort850': (('time', 'latitude', 'longitude'), res)},
           coords={'time': t[idx], 'latitude': tlat, 'longitude': tlon},
           attrs={'description': '850 hPa relative vorticity, ERA5, triangular truncation T42', 'units': 's-1',
                  'source': src, 'script': 'scripts/build_vort_t42.py'}).to_netcdf(out)
print('saved', out)
