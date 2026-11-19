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

v2 (18 Nov 2026, after the line-by-line audit docs/lps_method_audit.md; v1 kept as lps_hb_v1_2026-11-18.py):
 a. Table 1 upper bounds applied (depression needs 4-10 hPa AND 8.5-13.5 m/s) [HB15 Table 1; audit A9].
 b. The closed SLP contour must surround the vortex centre [HB15 2.2.2 "closed contours surrounding the vortex
    centre"; audit A8].
 c. Off-grid feature points: TRACK refines grid maxima to off-grid maxima by B-spline interpolation + local
    maximisation [Hodges 1995 sec 3]. Stand-in: 3-point parabolic fit in latitude and longitude around the grid
    maximum (no B-spline library); position moves by < 1 grid length [audit B5].
 d. Linking constraints from Hodges (1999) Table 1 (worked example = Indian monsoon depressions): upper-bound 6-h
    displacement 3.5 deg for 20S-20N (same bound across a one-step gap), 4.0 deg for 20-30 deg, 5.0 deg poleward; adaptive track-smoothness limit
    Cmax(mean displacement) = 1.0, 1.0, 0.2, 0.08 at 0, 1, 2, 5 deg (piecewise linear, 0.08 beyond 5 deg) with the
    local smoothness psi = w1 (1 - T1.T2) + w2 (1 - 2 sqrt(d1 d2) / (d1 + d2)), w1 = 0.2, w2 = 0.8 [Hodges 1995
    eq. 3; Hodges 1999]. TRACK minimises the summed psi over all tracks with forward/backward exchanges [Hodges
    1994]; we link greedily, smallest psi first, under the same constraints. Gaps: one missing 6-h step bridged
    (TRACK uses phantom points [Hodges 1994]; V20 allow 12 h) [audit B6, B7].
 e. Optional precomputed vorticity (e.g. T42-truncated, scripts/build_vort_t42.py) [audit B1 — tested both ways].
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
CATS = [  # name, min |SLP anom| hPa, max |SLP anom|, min wind m/s, max wind  [HB15 Table 1]
    ('deep depression', 10.0, None, 13.5, None),
    ('depression', 4.0, 10.0, 8.5, 13.5),
    ('low', 2.0, None, None, None),
]
# [Hodges 1999 Table 1] zonal upper-bound displacement per 6 h (deg geodesic): (|lat| upper bound, dmax)
DMAX_ZONES = [(20.0, 3.5), (30.0, 4.0), (90.0, 5.0)]
W1, W2 = 0.2, 0.8                                   # [Hodges 1999; Hodges 1995]
CMAX_D = np.array([0.0, 1.0, 2.0, 5.0]); CMAX_V = np.array([1.0, 1.0, 0.2, 0.08])   # [Hodges 1999 Table 1]
MAX_MISSED_STEPS = 1                                 # one phantom step = 12 h gap [Hodges 1994; V20 12 h]
CONTOUR_MODE = 'depth'   # 'depth': field rises by X hPa from the minimum within 500 km (TempestExtremes test, V20)
                         # 'level': the anomaly contour at -X hPa is closed and encloses the vortex centre
                         #          (literal HB15 2.2.2: "closed contours surrounding the vortex centre ... with values
                         #          given in Table 1"); closed = the region <= -X hPa does not reach the data edge
GAP_PENALTY = 1.0     # > any allowed psi (Cmax <= 1) so a gap link is taken only when no direct link exists


def dmax_at(lat):
    a = abs(lat)
    for ub, d in DMAX_ZONES:
        if a <= ub:
            return d
    return DMAX_ZONES[-1][1]


def _unit(lat, lon):
    p, l = np.deg2rad(lat), np.deg2rad(lon)
    return np.array([np.cos(p) * np.cos(l), np.cos(p) * np.sin(l), np.sin(p)])


def smoothness(p0, p1, p2, nstep2=1.0):
    """Local smoothness psi over three points on the sphere [Hodges 1995 eq. 3 with tangents eq. 8-9].
    nstep2 = number of 6-h steps between p1 and p2 (speeds compared per step across a bridged gap)."""
    a, b, c = _unit(*p0), _unit(*p1), _unit(*p2)
    d1 = np.arccos(np.clip(a @ b, -1, 1)); d2 = np.arccos(np.clip(b @ c, -1, 1)) / nstep2
    if d1 == 0 and d2 == 0:
        return 0.0
    if d1 == 0 or d2 == 0:
        return W2
    t_in = (a @ b) * b - a; t_in /= np.linalg.norm(t_in)      # tangent at b, direction arriving from a [H95 eq 8]
    t_out = c - (b @ c) * b; t_out /= np.linalg.norm(t_out)                              # direction leaving b
    return W1 * (1 - float(t_in @ t_out)) + W2 * (1 - 2 * np.sqrt(d1 * d2) / (d1 + d2))


def cmax_at(mean_disp_deg):
    return float(np.interp(mean_disp_deg, CMAX_D, CMAX_V, right=CMAX_V[-1]))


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
            la, lo, zz = _refine(z, iy[k], ix[k], lat, lon)
            if all(gc_deg(la, lo, a, b) > DEDUP_DEG for a, b, _ in kept):
                kept.append((la, lo, zz))
        out.append(kept)
    return out


def _refine(z, i, j, lat, lon):
    """Off-grid maximum by a 3-point parabola in each direction (stand-in for [Hodges 1995] B-spline + local
    maximisation). Returns (lat, lon, value)."""
    ny, nx = z.shape
    def para(fm, f0, fp):
        den = fm - 2 * f0 + fp
        if not np.isfinite(den) or den >= 0:
            return 0.0, f0
        off = 0.5 * (fm - fp) / den
        off = float(np.clip(off, -0.5, 0.5))
        return off, f0 - 0.25 * (fm - fp) * off
    oy, vy = para(z[i - 1, j], z[i, j], z[i + 1, j]) if 0 < i < ny - 1 else (0.0, z[i, j])
    ox, vx = para(z[i, j - 1], z[i, j], z[i, j + 1]) if 0 < j < nx - 1 else (0.0, z[i, j])
    dlat = lat[1] - lat[0]; dlon = lon[1] - lon[0]
    return float(lat[i] + oy * dlat), float(lon[j] + ox * dlon), float(max(vy, vx))


def stitch(cands, times):
    """Link candidates into tracks under the [Hodges 1999] constraints: 6-h displacement <= zonal dmax (scaled by
    the number of 6-h steps since the track's last point, at most MAX_MISSED_STEPS missed), and, once a track has
    two points, local smoothness psi <= Cmax(mean displacement). Greedy: smallest psi (or smallest d/dmax for
    tracks with one point) first. (TRACK instead minimises the summed psi globally [Hodges 1994].)"""
    times = pd.DatetimeIndex(times)
    step_h = 6.0
    open_tr, done = [], []
    for i, pts in enumerate(cands):
        t = times[i]
        still = []
        for tr in open_tr:
            if (t - tr['t'][-1]) / pd.Timedelta(hours=1) > step_h * (1 + MAX_MISSED_STEPS):
                done.append(tr)
            else:
                still.append(tr)
        open_tr = still
        pairs = []
        for j, tr in enumerate(open_tr):
            nstep = (t - tr['t'][-1]) / pd.Timedelta(hours=1) / step_h
            la0, lo0 = tr['lat'][-1], tr['lon'][-1]
            for k, (la, lo, _) in enumerate(pts):
                d = gc_deg(la0, lo0, la, lo)
                if d > dmax_at(la0):   # also across a bridged gap: no extra room (V20 use 3 deg within 12 h)
                    continue
                if len(tr['t']) >= 2:
                    p0 = (tr['lat'][-2], tr['lon'][-2]); p1 = (la0, lo0)
                    psi = smoothness(p0, p1, (la, lo), nstep)
                    d_prev = gc_deg(p0[0], p0[1], la0, lo0)
                    if psi > cmax_at(0.5 * (d_prev + d / nstep)):
                        continue
                    cost = psi
                else:
                    cost = d / dmax_at(la0)
                if nstep > 1:          # bridging a missing step: phantom point carries the maximum penalty
                    cost += GAP_PENALTY  # [Hodges 1994 eq. 3: D = phi_max when a phantom point is involved]
                pairs.append((cost, j, k))
        pairs.sort(key=lambda x: x[0])
        used, taken_tr = set(), set()
        for cost, j, k in pairs:
            if j in taken_tr or k in used:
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


def _closed(anom2d, iy0, ix0, depth, lat, lon, radius_km=RADIUS_KM, vortex=None):
    """Closed-contour test as described for TempestExtremes in [V20 sec. 2.3]: starting at the SLP-anomaly minimum,
    every path away from it must see the field rise by >= depth (hPa) before reaching radius_km. Implemented as a
    flood fill over cells with anomaly < min + depth: closed if the fill stays within radius_km. Depth = the
    [HB15 Table 1] amplitude; radius = the [HB15] 500 km search radius. v2: with vortex=(iy, ix) the vortex-centre
    grid cell must lie inside the closed region [HB15 "closed contours surrounding the vortex centre"]."""
    thr = anom2d[iy0, ix0] + depth
    seen = np.zeros(anom2d.shape, bool); stack = [(iy0, ix0)]; seen[iy0, ix0] = True
    inside = np.zeros(anom2d.shape, bool); inside[iy0, ix0] = True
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
                    stack.append((a, b)); inside[a, b] = True
                elif not np.isfinite(anom2d[a, b]):
                    return False
            elif not (0 <= a < ny and 0 <= b < nx):
                return False
    return inside if vortex is None else bool(inside[vortex])


def _closed_level(anom2d, iy0, ix0, level, vortex):
    """'level' reading: region anomaly <= -level hPa connected to the SLP minimum; closed if it does not touch the
    array edge or missing data; must contain the vortex-centre cell [HB15 2.2.2, Table 1]."""
    reg = np.nan_to_num(anom2d, nan=0.0) <= -level
    if not reg[iy0, ix0]:
        return False
    lab, _ = ndimage.label(reg)
    r = lab == lab[iy0, ix0]
    if r[0, :].any() or r[-1, :].any() or r[:, 0].any() or r[:, -1].any() or (r & ~np.isfinite(anom2d)).any():
        return False
    return bool(r[vortex])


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
    for name, pmin, pmax, wmin, wmax_ in CATS:
        ok = amp >= pmin and (pmax is None or amp <= pmax) and (wmin is None or wmax >= wmin) and \
             (wmax_ is None or wmax <= wmax_)
        closed = (_closed(anom2d, iy0, ix0, pmin, lat, lon, vortex=(ivy, ivx)) if CONTOUR_MODE == 'depth'
                  else _closed_level(anom2d, iy0, ix0, pmin, (ivy, ivx)))
        if ok and closed:
            cat = name
            break
    return amp, wmax, cat


def track_lps(u850, v850, msl, u10, v10, t850_jja, sp_jja, t0=None, t1=None, zs=None, vort=None):
    """Full HB15 pipeline. Inputs 6-hourly on a common regular grid (latitude descending). Returns a DataFrame of
    track points (track_id, time, lat, lon, vort850, slp_anom_hPa, wind10_max, point_category, in_domain,
    track_category)."""
    anom = slp_anomaly(msl)
    if t0 is not None:
        sl = slice(t0, t1)
        u850, v850, anom, u10, v10 = (x.sel(time=sl) for x in (u850, v850, anom, u10, v10))
    if vort is None:
        vort = relative_vorticity(u850, v850)
    else:                                            # precomputed (e.g. T42) on the same grid
        vort = vort.sel(time=u850.time).transpose('time', 'latitude', 'longitude')
        assert np.allclose(vort.latitude, u850.latitude) and np.allclose(vort.longitude, u850.longitude)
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
