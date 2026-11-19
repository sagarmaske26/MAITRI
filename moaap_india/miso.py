"""MISO plugin for MOAAP: the monsoon intraseasonal oscillation as trackable wet/dry band objects.

Method (all steps are standard; see README for references)
1. Daily rain anomaly from GPCP 1DD (minus a smoothed daily climatology: mean + first 3 harmonics).
2. 25-90-day Lanczos band-pass (Duchon 1979), 201 weights.
3. Regression of the band-passed rain on the MISO index (MISO1, MISO2; Suhas et al. 2013, IITM real-time
   index) over JJAS of a training period -> two fixed maps A, B.
4. MISO rain for any day = A * MISO1(day) + B * MISO2(day). Only the part of the rain that follows the index
   is kept (MJO, local slow anomalies and noise drop out).
5. Objects (``track_miso``; every rule from the literature, tags refer to the README reference list):
   - wet band: MISO rain >= +1 sigma, dry band: <= -1 sigma, where sigma = JJAS standard deviation of the
     25-90-day filtered rain at each grid point [ZL17: envelopes P' > sigma_P, sigma at each grid point;
     K25: "JJAS standard deviation of the ISO-filtered rainfall"; +-1 sigma also R10, S13, K21r];
   - inside the MISO index domain 60.5-95.5E, 12.5S-30.5N [S13];
   - each daily object: contiguous cells, diagonal neighbours NOT connected, area >= 3e5 km2 [KC16, KC20];
   - objects on consecutive days are linked when they overlap by >= 50 % of the grid points of either
     object [KC16, KC20]; linked chains form one band;
   - a band must last >= 3 consecutive days [R10, K21r].
   Tags: ZL17 Zhang & Ling 2017; K25 Kottapalli & Vinayachandran 2025; R10 Rajeevan et al. 2010; S13 Suhas et al. 2013;
   K21r Kikuchi 2021; KC16/KC20 Kerns & Chen 2016/2020 (full references in README).
   Deviation (stated in README): KC20 keep split/merged systems as separate overlapping systems; here a
   split or merger joins everything into one band (union of the chain).
6. Characteristics per object: times, area, centroid lat/lon track, mean and peak MISO rain,
   northward speed (deg/day) from a linear fit of the centroid latitude.

Because the band-pass needs months of data, steps 1-4 run on the long daily record (``build_miso_rain``),
not inside a short MOAAP run - the same approach MOAAP itself uses for background fields.
"""
from __future__ import annotations
import glob
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

MISO_DOMAIN = (60.5, 95.5, -12.5, 30.5)  # lon0, lon1, lat0, lat1 (Suhas et al. 2013)


def lanczos_bandpass_weights(nwts=201, low_days=25, high_days=90):
    """Lanczos band-pass weights (Duchon 1979) = low-pass(1/low_days) - low-pass(1/high_days)."""
    def lowpass(fc):
        n = (nwts - 1) // 2
        k = np.arange(-n, n + 1)
        w = np.zeros(nwts)
        w[n] = 2 * fc
        kk = k[k != 0]
        sigma = np.sin(np.pi * kk / n) * n / (np.pi * kk)
        w[k != 0] = np.sin(2 * np.pi * fc * kk) / (np.pi * kk) * sigma
        return w
    return lowpass(1.0 / low_days) - lowpass(1.0 / high_days)


def read_gpcp_1dd(folder, box=(30, 150, -30, 50), years=None, nproc=16):
    """Read GPCP 1DD v1.3 daily files (one per day) into [time, lat, lon]; negative fill values -> NaN."""
    from multiprocessing import Pool
    files = sorted(glob.glob(folder + '/gpcp_v01r03_daily_d*.nc'))
    if years is not None:
        files = [f for f in files if int(f.split('_d')[-1][:4]) in years]

    def _sel(d):
        return d['precip'].sel(latitude=slice(box[2], box[3]), longitude=slice(box[0], box[1]))
    with xr.open_dataset(files[0]) as d0:
        s = _sel(d0)
        lat, lon = s.latitude.values, s.longitude.values
    with Pool(nproc) as p:
        out = p.map(_read_one, [(f, box) for f in files], chunksize=50)
    t = pd.DatetimeIndex([o[0] for o in out])
    x = np.stack([o[1] for o in out])
    da = xr.DataArray(x, coords={'time': t, 'lat': lat, 'lon': lon}, dims=('time', 'lat', 'lon')).sortby('time')
    return da.reindex(time=pd.date_range(da.time.values[0], da.time.values[-1]))


def _read_one(args):
    f, box = args
    with xr.open_dataset(f) as d:
        x = d['precip'].sel(latitude=slice(box[2], box[3]), longitude=slice(box[0], box[1])).values[0].astype('float32')
        return pd.Timestamp(d.time.values[0]), np.where(x < 0, np.nan, x)


def bandpass_anomaly(pr, low_days=25, high_days=90, nwts=201):
    """Daily anomaly (minus mean + 3 harmonics climatology), Lanczos band-passed; filter edges are dropped."""
    pr = pr.interpolate_na('time', limit=5)
    doy = pr.time.dt.dayofyear
    clim = pr.groupby(doy).mean()
    f = np.fft.rfft(clim.fillna(0).values, axis=0)
    f[4:] = 0
    clim_s = xr.DataArray(np.fft.irfft(f, n=clim.sizes['dayofyear'], axis=0), coords=clim.coords)
    anom = (pr.groupby(doy) - clim_s).drop_vars('dayofyear').fillna(0)
    w = lanczos_bandpass_weights(nwts, low_days, high_days)
    filt = xr.apply_ufunc(lambda x: np.apply_along_axis(lambda s: np.convolve(s, w, mode='same'), 0, x), anom)
    h = (nwts - 1) // 2
    return filt.isel(time=slice(h, -h))


def read_miso_index(csv):
    """IITM MISO index CSV (Day_Index, MISO1, MISO2, MISO_Phase, year, date, amplitude) -> DataFrame by date."""
    return pd.read_csv(csv, parse_dates=['date']).set_index('date')


def fit_regression_maps(filt, idx, months=(6, 7, 8, 9)):
    """Least-squares maps A, B with filt(t) ~ A*MISO1(t) + B*MISO2(t) over the given months; returns A, B, R2."""
    days = idx[idx.index.month.isin(months)].index.intersection(pd.DatetimeIndex(filt.time.values))
    P = np.c_[idx.loc[days, 'MISO1'], idx.loc[days, 'MISO2']]
    Y = filt.sel(time=days).values.reshape(len(days), -1)
    coef, *_ = np.linalg.lstsq(P, Y, rcond=None)
    fit = P @ coef
    r2 = 1 - ((Y - fit) ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0)
    shp = filt.shape[1:]
    mk = lambda a: xr.DataArray(a.reshape(shp), coords={'lat': filt.lat, 'lon': filt.lon}, dims=('lat', 'lon'))
    return mk(coef[0]), mk(coef[1]), mk(r2), len(days)


def miso_rain(A, B, idx, t0, t1):
    """Daily MISO-related rain anomaly (mm/day) for t0..t1 from the regression maps and the index."""
    d = idx.loc[t0:t1]
    rec = np.einsum('t,yx->tyx', d.MISO1.values, A.values) + np.einsum('t,yx->tyx', d.MISO2.values, B.values)
    da = xr.DataArray(rec.astype('float32'), coords={'time': pd.DatetimeIndex(d.index.values), 'lat': A.lat, 'lon': A.lon},
                      dims=('time', 'lat', 'lon'), name='miso_rain')
    da.attrs = {'units': 'mm day-1', 'long_name': 'MISO-related rain anomaly (25-90-day GPCP rain regressed on MISO1/MISO2)'}
    return da


def track_miso_v0(mr, threshold=2.0, domain=MISO_DOMAIN, min_days=3, min_area_km2=3e5):
    """[v0, 13 Nov 2026, kept for comparison; thresholds were own choices] Label MISO wet (>= +threshold) and dry (<= -threshold) bands as space-time objects.

    mr: daily MISO rain [time, lat, lon] (regular lat/lon). Returns (wet_obj, dry_obj, characteristics) where the
    object arrays are int32 [time, lat, lon] (0 = none) and characteristics = {'wet': {id: {...}}, 'dry': {...}}.
    """
    lat, lon = mr.lat.values, mr.lon.values
    inside = ((lon[None, :] >= domain[0]) & (lon[None, :] <= domain[1]) &
              (lat[:, None] >= domain[2]) & (lat[:, None] <= domain[3]))
    dlat = np.abs(np.gradient(lat)).mean()
    dlon = np.abs(np.gradient(lon)).mean()
    cell_km2 = (111.2 * dlat) * (111.2 * dlon * np.cos(np.deg2rad(lat)))[:, None] * np.ones((1, len(lon)))
    times = pd.DatetimeIndex(mr.time.values)
    out, chars = {}, {}
    for kind, mask in (('wet', mr.values >= threshold), ('dry', mr.values <= -threshold)):
        mask = mask & inside[None]
        lab, n = ndimage.label(mask, structure=np.ones((3, 3, 3)))
        keep_obj = np.zeros_like(lab)
        ch, new = {}, 0
        for k, sl in enumerate(ndimage.find_objects(lab), start=1):
            if sl is None:
                continue
            sub = lab[sl] == k
            tidx = np.arange(sl[0].start, sl[0].stop)
            area = np.array([(cell_km2[sl[1], sl[2]] * sub[i]).sum() for i in range(sub.shape[0])])
            if len(tidx) < min_days or area.max() < min_area_km2:
                continue
            new += 1
            keep_obj[sl][sub] = new
            vals = mr.values[sl]
            la = lat[sl[1]][None, :, None] * np.ones_like(sub, dtype=float)
            lo = lon[sl[2]][None, None, :] * np.ones_like(sub, dtype=float)
            wts = np.where(sub, np.abs(vals), 0.0)
            wsum = wts.sum((1, 2))
            clat = (la * wts).sum((1, 2)) / np.where(wsum > 0, wsum, np.nan)
            clon = (lo * wts).sum((1, 2)) / np.where(wsum > 0, wsum, np.nan)
            ok = np.isfinite(clat)
            speed = np.polyfit(np.arange(len(clat))[ok], clat[ok], 1)[0] if ok.sum() >= 3 else np.nan
            ch[new] = {'times': times[tidx].values, 'area_km2': area,
                       'track': np.c_[clat, clon],
                       'mean_miso_rain': np.array([vals[i][sub[i]].mean() if sub[i].any() else np.nan for i in range(sub.shape[0])]),
                       'peak_miso_rain': np.array([(vals[i][sub[i]].max() if kind == 'wet' else vals[i][sub[i]].min()) if sub[i].any() else np.nan for i in range(sub.shape[0])]),
                       'northward_speed_deg_per_day': float(speed),
                       'lifetime_days': int(len(tidx))}
        out[kind] = keep_obj.astype(np.int32)
        chars[kind] = ch
    return out['wet'], out['dry'], chars


def filtered_sigma(filt, months=(6, 7, 8, 9), years=(1998, 2020)):
    """JJAS standard deviation of the 25-90-day filtered rain at each grid point [ZL17, K25]."""
    t = pd.DatetimeIndex(filt.time.values)
    sel = t.month.isin(months) & (t.year >= years[0]) & (t.year <= years[1])
    return filt.isel(time=np.where(sel)[0]).std('time')


def track_miso(mr, sigma, n_sigma=1.0, domain=MISO_DOMAIN, min_area_km2=3e5, min_overlap_frac=0.5, min_days=3):
    """Literature-based MISO band objects (see module docstring, step 5).

    mr: daily MISO rain [time, lat, lon]; sigma: [lat, lon] from ``filtered_sigma``.
    Returns (wet_obj, dry_obj, characteristics), same layout as ``track_miso_v0``.
    """
    lat, lon = mr.lat.values, mr.lon.values
    sig = sigma.sel(lat=mr.lat, lon=mr.lon).values
    inside = ((lon[None, :] >= domain[0]) & (lon[None, :] <= domain[1]) &
              (lat[:, None] >= domain[2]) & (lat[:, None] <= domain[3]))
    dlat = np.abs(np.gradient(lat)).mean(); dlon = np.abs(np.gradient(lon)).mean()
    cell_km2 = (111.2 * dlat) * (111.2 * dlon * np.cos(np.deg2rad(lat)))[:, None] * np.ones((1, len(lon)))
    times = pd.DatetimeIndex(mr.time.values)
    cross = ndimage.generate_binary_structure(2, 1)      # no diagonal connectivity [KC20]
    out, chars = {}, {}
    for kind, sign in (('wet', 1.0), ('dry', -1.0)):
        mask = (sign * mr.values >= n_sigma * sig[None]) & inside[None]
        # 1) daily objects >= min area
        daily = []                                          # per day: list of boolean masks
        for t in range(mask.shape[0]):
            lab, n = ndimage.label(mask[t], structure=cross)
            objs = [lab == k for k in range(1, n + 1)]
            daily.append([o for o in objs if cell_km2[o].sum() >= min_area_km2])
        # 2) link consecutive days by overlap >= 50 % of either object [KC16, KC20] (union-find)
        nodes = [(t, i) for t in range(len(daily)) for i in range(len(daily[t]))]
        parent = {n_: n_ for n_ in nodes}
        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]; a = parent[a]
            return a
        for t in range(len(daily) - 1):
            for i, a in enumerate(daily[t]):
                for j, b in enumerate(daily[t + 1]):
                    ov = (a & b).sum()
                    if ov and ov >= min_overlap_frac * min(a.sum(), b.sum()):
                        parent[find((t, i))] = find((t + 1, j))
        groups = {}
        for n_ in nodes:
            groups.setdefault(find(n_), []).append(n_)
        # 3) lifetime >= min_days consecutive days [R10]
        obj = np.zeros(mask.shape, dtype=np.int32); ch = {}; new = 0
        for g in sorted(groups.values(), key=lambda g: min(t for t, _ in g)):
            tset = sorted({t for t, _ in g})
            if len(tset) < min_days:
                continue
            new += 1
            band = np.zeros(mask.shape, bool)
            for t, i in g:
                band[t] |= daily[t][i]
            obj[band] = new
            tidx = np.array(tset)
            sub = band[tidx]; vals = mr.values[tidx]
            area = np.array([cell_km2[s_].sum() for s_ in sub])
            wts = np.where(sub, np.abs(vals), 0.0); wsum = wts.sum((1, 2))
            clat = (lat[None, :, None] * wts).sum((1, 2)) / wsum
            clon = (lon[None, None, :] * wts).sum((1, 2)) / wsum
            speed = np.polyfit(tidx - tidx[0], clat, 1)[0]
            ch[new] = {'times': times[tidx].values, 'area_km2': area, 'track': np.c_[clat, clon],
                       'mean_miso_rain': np.array([v[s_].mean() for v, s_ in zip(vals, sub)]),
                       'peak_miso_rain': np.array([(v[s_].max() if sign > 0 else v[s_].min()) for v, s_ in zip(vals, sub)]),
                       'northward_speed_deg_per_day': float(speed), 'lifetime_days': int(len(tidx)),
                       'n_daily_objects': len(g)}
        out[kind] = obj; chars[kind] = ch
    return out['wet'], out['dry'], chars


def to_moaap_grid(obj_daily, times_daily, lat, lon, lon2d, lat2d, times):
    """Nearest-neighbour regrid of daily MISO objects to the MOAAP grid and (hourly) time axis.
    Each MOAAP time takes the object field of its calendar day."""
    lon2d = ((np.asarray(lon2d) + 360) % 360)
    iy = np.abs(lat[:, None, None] - np.asarray(lat2d)[None]).argmin(0)
    ix = np.abs(((lon[:, None, None] + 360) % 360) - lon2d[None]).argmin(0)
    day_of = pd.DatetimeIndex(times).normalize()
    dpos = {d: i for i, d in enumerate(pd.DatetimeIndex(times_daily).normalize())}
    out = np.zeros((len(times),) + np.asarray(lon2d).shape, dtype=np.int32)
    inside = (np.asarray(lat2d) >= lat.min()) & (np.asarray(lat2d) <= lat.max())
    for it, d in enumerate(day_of):
        j = dpos.get(d)
        if j is not None:
            out[it] = np.where(inside, obj_daily[j][iy, ix], 0)
    return out
