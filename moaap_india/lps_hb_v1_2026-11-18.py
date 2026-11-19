"""Monsoon low-pressure system (LPS) tracker following Hurley & Boos (2015) — the method named in the MAITRI proposal.

Sources (tags used below):
  [HB15] Hurley, J. V., & Boos, W. R. (2015). A global climatology of monsoon low-pressure systems.
         Q. J. R. Meteorol. Soc., 141, 1049-1064. (read in full: sec. 2.1, 2.2, Table 1, Fig. 1)
  [V20]  Vishnu, S., Boos, W. R., Ullrich, P. A., & O'Brien, T. A. (2020). Assessing historical variability of South
         Asian monsoon lows and depressions with an optimized tracking algorithm. J. Geophys. Res. Atmos., 125,
         e2020JD032977. (read: sec. 2-3) — used ONLY where HB15 relies on the TRACK program, which is not available.

Steps
 1. 850 hPa relative vorticity from 6-hourly u, v [HB15 2.1: ERA-Interim 6-hourly 0.7 deg; here ERA5 0.75 deg].
 2. Candidates: vorticity maxima above 0.5e-5 s-1 [HB15 2.2.1]. TRACK's feature-point identification is not
    available; we take 8-neighbour local maxima and keep only the strongest within 5 deg great-circle distance [V20].
 3. Linking: HB15 use TRACK's cost function (Hodges 1994). Replaced by the V20 stitching rule: a point is linked to
    a track when it lies within 3 deg of the track's last point, with gaps of up to 12 h allowed [V20 sec. 2.3].
 4. Keep tracks lasting >= 2 days with >= 1 point inside the monsoon domain; the domain's poleward bound lies 5 deg
    poleward of the JJA (1979-2012) climatological 850 hPa temperature maximum at each longitude, masked where the
    summer-mean 850 hPa surface is below ground [HB15 2.2.2, Fig. 1].
 5. At each 6-h point: MSLP anomaly = MSLP minus its 21-day smoothed time series [HB15 2.2.2]; the anomaly minimum
    within 500 km of the vortex centre; maximum 10 m wind speed within 500 km [HB15].
    Closed-contour condition [HB15: minima "defined by closed contours surrounding the vortex centre"]. HB15 give no
    algorithm; we use the TempestExtremes closed-contour test described in [V20]: from the anomaly minimum the field
    must rise by >= X hPa (the Table-1 amplitude) in every direction before 500 km [HB15 radius].
    (First version, 18 Nov: "region <= -X hPa containing the vortex and not touching the edge" -> far too permissive,
    102 LPS over India in JJAS 2006 vs ~16/summer in HB15; replaced.)
 5b. Orography filter [V20 sec. 2.3]: keep a track only if, for >= 24 cumulative hours, the maximum surface
    geopotential within 2 deg of the centre is < 8000 m2 s-2 (removes spurious lows from SLP extrapolated below high
    terrain, e.g. Himalaya/Tibet/Assam hills). Not in HB15; added after the 2006 check (68 'LPS' over India in JJAS
    vs ~16/summer in HB15, most extra ones over high terrain).
 6. Category = strongest Table-1 category met simultaneously at any point inside the monsoon domain [HB15 Table 1]:
    low: |SLP anom| >= 2 hPa; depression: 4-10 hPa AND wind 8.5-13.5 m/s; deep depression: >= 10 hPa AND >= 13.5 m/s.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

R_EARTH = 6.371e6
VORT_MIN = 0.5e-5          # s-1 [HB15]
DEDUP_DEG = 5.0            # [V20]
LINK_DEG = 3.0             # [V20]
MAX_GAP_H = 12             # [V20]
MIN_LIFE_H = 48            # 2 days [HB15]
RADIUS_KM = 500.0          # [HB15]
SMOOTH_DAYS = 21           # [HB15]
ZS_MAX = 8000.0            # m2 s-2 [V20]
ZS_RADIUS_DEG = 2.0        # [V20]
ZS_MIN_HOURS = 24          # [V20]
CATS = [  # name, min |SLP anom| hPa, min wind m/s  [HB15 Table 1]
    ('deep depression', 10.0, 13.5),
    ('depression', 4.0, 8.5),
    ('low', 2.0, None),
]


def gc_deg(lat1, lon1, lat2, lon2):
    """Great-circle distance in degrees."""
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dl = np.deg2rad(np.asarray(lon2) - np.asarray(lon1))
    c = np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(dl)
    return np.rad2deg(np.arccos(np.clip(c, -1, 1)))


def relative_vorticity(u, v):
    """zeta = dv/dx - du/dy + u tan(phi)/a on a regular lat/lon grid (centred differences)."""
    lat = np.deg2rad(u.latitude.values); lon = np.deg2rad(u.longitude.values)
    dvdlon = np.gradient(v.values, lon, axis=-1)
    dudlat = np.gradient(u.values * np.cos(lat)[:, None], lat, axis=-2)
    coslat = np.cos(lat)[:, None]
    zeta = (dvdlon - dudlat) / (R_EARTH * coslat)
    return xr.DataArray(zeta.astype('float32'), coords=u.coords, dims=u.dims, name='vort850')


def monsoon_domain_poleward_lat(t850_jja, sp_jja, lon_out):
    """Poleward bound (deg N) of the NH monsoon domain at each longitude [HB15 2.2.2, Fig. 1]."""
    t = t850_jja.where(sp_jja > 850e2)               # mask where the 850 hPa surface is below ground
    t = t.sel(latitude=slice(60, 0))
    latmax = t.latitude.values[np.nanargmax(np.nan_to_num(t.values, nan=-1e9), axis=0)]
    bound = xr.DataArray(latmax + 5.0, coords={'longitude': t.longitude}, dims='longitude')
    return bound.interp(longitude=lon_out, method='nearest').values


def detect_candidates(vort, times):
    """Per time step: list of (lat, lon, vort) vorticity maxima > VORT_MIN, strongest within 5 deg kept [HB15, V20]."""
    lat = vort.latitude.values; lon = vort.longitude.values
    out = []
    for i in range(vort.shape[0]):
        z = vort.values[i]
        mx = ndimage.maximum_filter(z, size=3, mode='nearest')
        iy, ix = np.where((z == mx) & (z > VORT_MIN))
        order = np.argsort(-z[iy, ix])
        kept = []
        for k in order:
            la, lo = lat[iy[k]], lon[ix[k]]
            if all(gc_deg(la, lo, a, b) > DEDUP_DEG for a, b, _ in kept):
                kept.append((la, lo, float(z[iy[k], ix[k]])))
        out.append(kept)
    return out


def stitch(cands, times):
    """Link candidates into tracks: within 3 deg of the last point, gaps <= 12 h [V20]."""
    times = pd.DatetimeIndex(times)
    open_tr, done = [], []
    for i, pts in enumerate(cands):
        t = times[i]
        still = []
        for tr in open_tr:
            if (t - tr['t'][-1]) / pd.Timedelta(hours=1) > MAX_GAP_H:
                done.append(tr)
            else:
                still.append(tr)
        open_tr = still
        used = set()
        # greedy: tracks with the closest candidate first
        pairs = sorted(((gc_deg(tr['lat'][-1], tr['lon'][-1], la, lo), j, k)
                        for j, tr in enumerate(open_tr) for k, (la, lo, _) in enumerate(pts)), key=lambda x: x[0])
        taken_tr = set()
        for d, j, k in pairs:
            if d > LINK_DEG or j in taken_tr or k in used:
                continue
            la, lo, z = pts[k]
            tr = open_tr[j]; tr['t'].append(t); tr['lat'].append(la); tr['lon'].append(lo); tr['vort'].append(z)
            taken_tr.add(j); used.add(k)
        for k, (la, lo, z) in enumerate(pts):
            if k not in used:
                open_tr.append({'t': [t], 'lat': [la], 'lon': [lo], 'vort': [z]})
    done += open_tr
    return done


def slp_anomaly(msl):
    """MSLP minus its 21-day smoothed (centred running mean) time series, in hPa [HB15]."""
    dt_h = float((msl.time.values[1] - msl.time.values[0]) / np.timedelta64(1, 'h'))
    steps = int(round(SMOOTH_DAYS * 24 / dt_h)) + 1   # odd window centred on each time (21 days inclusive)
    bg = msl.rolling(time=steps, center=True, min_periods=steps).mean()
    return ((msl - bg) / 100.0).astype('float32')


def _closed(anom2d, iy0, ix0, depth, lat, lon, radius_km=RADIUS_KM):
    """Closed-contour test as described for TempestExtremes in [V20 sec. 2.3]: starting at the SLP-anomaly minimum,
    every path away from it must see the field rise by >= depth (hPa) before reaching radius_km. Implemented as a
    flood fill over cells with anomaly < min + depth: closed if the fill stays within radius_km. Depth = the
    [HB15 Table 1] amplitude; radius = the [HB15] 500 km search radius."""
    thr = anom2d[iy0, ix0] + depth
    seen = np.zeros(anom2d.shape, bool); stack = [(iy0, ix0)]; seen[iy0, ix0] = True
    la0, lo0 = lat[iy0], lon[ix0]
    ny, nx = anom2d.shape
    while stack:
        i, j = stack.pop()
        if gc_deg(la0, lo0, lat[i], lon[j]) * 111.2 > radius_km:
            return False
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            a, b = i + di, j + dj
            if 0 <= a < ny and 0 <= b < nx and not seen[a, b]:
                seen[a, b] = True
                if np.isfinite(anom2d[a, b]) and anom2d[a, b] < thr:
                    stack.append((a, b))
                elif not np.isfinite(anom2d[a, b]):
                    return False
            elif not (0 <= a < ny and 0 <= b < nx):
                return False
    return True


def classify_point(anom2d, wind2d, lat, lon, la, lo):
    """|SLP anomaly| with a closed contour around the vortex, and max 10 m wind, within 500 km [HB15]."""
    d_km = gc_deg(la, lo, lat[:, None], lon[None, :]) * 111.2
    near = d_km <= RADIUS_KM
    if not near.any() or np.isnan(anom2d[near]).all():
        return np.nan, np.nan, None
    a = np.where(near, anom2d, np.nan)
    iy0, ix0 = np.unravel_index(np.nanargmin(a), a.shape)
    amp = -float(anom2d[iy0, ix0])
    wmax = float(np.nanmax(np.where(near, wind2d, np.nan)))
    ivy, ivx = np.abs(lat - la).argmin(), np.abs(lon - lo).argmin()
    cat = None
    for name, pmin, wmin in CATS:
        if amp >= pmin and (wmin is None or wmax >= wmin) and _closed(anom2d, iy0, ix0, pmin, lat, lon):
            cat = name
            break
    return amp, wmax, cat


def track_lps(u850, v850, msl, u10, v10, t850_jja, sp_jja, t0=None, t1=None, zs=None):
    """Full HB15 pipeline. Inputs 6-hourly on a common regular grid (latitude descending). Returns a DataFrame of
    track points (track_id, time, lat, lon, vort850, slp_anom_hPa, wind10_max, point_category, in_domain,
    track_category)."""
    anom = slp_anomaly(msl)
    if t0 is not None:
        sl = slice(t0, t1)
        u850, v850, anom, u10, v10 = (x.sel(time=sl) for x in (u850, v850, anom, u10, v10))
    vort = relative_vorticity(u850, v850)
    wind = np.sqrt(u10 ** 2 + v10 ** 2)
    times = pd.DatetimeIndex(vort.time.values)
    lat, lon = vort.latitude.values, vort.longitude.values
    bound = monsoon_domain_poleward_lat(t850_jja, sp_jja, lon)
    tracks = stitch(detect_candidates(vort, times), times)
    rows, tid = [], 0
    rank = {None: 0, 'low': 1, 'depression': 2, 'deep depression': 3}
    for tr in tracks:
        life_h = (tr['t'][-1] - tr['t'][0]) / pd.Timedelta(hours=1)
        if life_h < MIN_LIFE_H:
            continue
        ind = [la >= 0 and la <= bound[np.abs(lon - lo).argmin()] for la, lo in zip(tr['lat'], tr['lon'])]
        if not any(ind):
            continue
        if zs is not None:
            zl, zo = zs.latitude.values, zs.longitude.values
            low_h = sum(float(np.nanmax(np.where(gc_deg(la, lo, zl[:, None], zo[None, :]) <= ZS_RADIUS_DEG, zs.values, np.nan))) < ZS_MAX
                        for la, lo in zip(tr['lat'], tr['lon'])) * 6
            if low_h < ZS_MIN_HOURS:
                continue
        tid += 1
        pts = []
        for t, la, lo, z, inn in zip(tr['t'], tr['lat'], tr['lon'], tr['vort'], ind):
            i = times.get_loc(t)
            amp, w, cat = classify_point(anom.values[i], wind.values[i], lat, lon, la, lo)
            pts.append(dict(track_id=tid, time=t, lat=la, lon=lo, vort850=z, slp_anom_hPa=amp,
                            wind10_max=w, point_category=cat, in_domain=inn))
        best = max((p['point_category'] for p in pts if p['in_domain']), key=lambda c: rank[c], default=None)
        for p in pts:
            p['track_category'] = best or 'none (vortex only)'
        rows += pts
    return pd.DataFrame(rows)
