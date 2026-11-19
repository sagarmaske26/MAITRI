"""LPS plugin for MOAAP: monsoon low-pressure systems from existing, published track catalogues.

This module does not invent a new LPS detector. It reads track files produced by published algorithms and
puts them on the MOAAP grid and time axis, so they can be overlaid on, and compared with, MOAAP objects.

Supported track sources
-----------------------
* ``tempestextremes``: StitchNodes text output ("start N yyyy mm dd hh" header, then one row per node).
  Location set in config/paths_local.json (LPS_TEMPESTEXTREMES_LOWDAT); e.g. a Low.dat file (6-hourly, 0.75 deg grid,
  algorithm of Vishnu et al. 2020; columns: i j lon lat PSI850 SLP ... year month day hour).
* ``hunt``: Hunt et al. LPS track catalogue CSV (point_id,time,lon,lat,track_id,vort,circulation,eccentricity,category).
  On this HPC: /scratch/deleted_monthly/sagar/raw_datasets/LPS_tracks_Hunt2021/lps-tracks_v2.1.2_1979-2019.csv

Output (MOAAP-like)
-------------------
* ``LPS_Objects`` [time, y, x] int32: object id = track id inside a disc of ``radius_km`` around the centre.
  The disc is a DISPLAY/ATTRIBUTION footprint, not a detected outline; the track points are the data.
* a dict ``{track_id: {'times', 'track' [n,2] lat/lon, 'slp' or 'vort', 'source'}}`` (pickled like MOAAP's
  per-object characteristics).
Tracks are linearly interpolated from 6-hourly to the MOAAP time step (positions only, inside a track's lifetime).
"""
from __future__ import annotations
import numpy as np
import pandas as pd

EARTH_R_KM = 6371.0


def read_tempestextremes(path, lon_col=2, lat_col=3, time_cols=(15, 16, 17, 18), extra_cols=None):
    """Read a TempestExtremes StitchNodes file into a DataFrame (track_id, time, lon, lat, + extra columns)."""
    extra_cols = extra_cols or {'psi850': 4, 'slp': 5}
    rows, tid = [], -1
    with open(path) as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == 'start':
                tid += 1
                continue
            y, mo, d, h = (int(p[c]) for c in time_cols)
            r = {'track_id': tid, 'time': pd.Timestamp(y, mo, d, h), 'lon': float(p[lon_col]), 'lat': float(p[lat_col])}
            for k, c in extra_cols.items():
                r[k] = float(p[c])
            rows.append(r)
    df = pd.DataFrame(rows)
    df['lon'] = ((df['lon'] + 180) % 360) - 180
    df['source'] = 'tempestextremes'
    return df


def read_hunt(path):
    """Read the Hunt et al. LPS catalogue CSV into the same DataFrame layout."""
    df = pd.read_csv(path)
    df['time'] = pd.to_datetime(df['time'], format='%d/%m/%Y %H:%M')
    df['lon'] = ((df['lon'] + 180) % 360) - 180
    df['source'] = 'hunt'
    return df[['track_id', 'time', 'lon', 'lat', 'vort', 'circulation', 'category', 'source']]


def select(df, t0, t1, box=None):
    """Keep tracks that have at least one point inside [t0, t1] (and inside box=(lon0, lon1, lat0, lat1) if given).
    Whole tracks are kept, so a track entering the box is not cut."""
    t0, t1 = pd.Timestamp(t0), pd.Timestamp(t1)
    m = (df.time >= t0) & (df.time <= t1)
    if box is not None:
        m &= (df.lon >= box[0]) & (df.lon <= box[1]) & (df.lat >= box[2]) & (df.lat <= box[3])
    keep = df.loc[m, 'track_id'].unique()
    return df[df.track_id.isin(keep)].sort_values(['track_id', 'time']).reset_index(drop=True)


def interpolate_tracks(df, times):
    """Linear interpolation of each track's centre to ``times`` (only within the track's own lifetime)."""
    times = pd.DatetimeIndex(times)
    out = []
    for tid, g in df.groupby('track_id'):
        g = g.drop_duplicates('time').set_index('time').sort_index()
        tt = times[(times >= g.index[0]) & (times <= g.index[-1])]
        if len(tt) == 0:
            continue
        x = g.index.view('int64').astype(float)
        xi = tt.view('int64').astype(float)
        # unwrap longitude so a track crossing the date line interpolates correctly
        lon = np.rad2deg(np.unwrap(np.deg2rad(g['lon'].values)))
        lon_i = ((np.interp(xi, x, lon) + 180) % 360) - 180
        out.append(pd.DataFrame({'track_id': tid, 'time': tt, 'lon': lon_i, 'lat': np.interp(xi, x, g['lat'].values)}))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=['track_id', 'time', 'lon', 'lat'])


def _great_circle_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dl = np.deg2rad(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * EARTH_R_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def tracks_to_masks(df_interp, lon2d, lat2d, times, radius_km=500.0):
    """MOAAP-style label array [time, y, x]: track_id + 1 inside a disc of radius_km around each centre (0 = none)."""
    times = pd.DatetimeIndex(times)
    lon2d = ((np.asarray(lon2d) + 180) % 360) - 180
    lat2d = np.asarray(lat2d)
    obj = np.zeros((len(times),) + lon2d.shape, dtype=np.int32)
    tindex = {t: i for i, t in enumerate(times)}
    for r in df_interp.itertuples(index=False):
        it = tindex.get(pd.Timestamp(r.time))
        if it is None:
            continue
        d = _great_circle_km(lat2d, lon2d, r.lat, r.lon)
        obj[it][d <= radius_km] = int(r.track_id) + 1
    return obj


def track_characteristics(df):
    """Per-track dict like MOAAP's object characteristics: times, track (lat, lon), and the source's intensity field."""
    out = {}
    for tid, g in df.groupby('track_id'):
        g = g.sort_values('time')
        d = {'times': pd.DatetimeIndex(g.time).values, 'track': np.c_[g.lat.values, g.lon.values], 'source': g.source.iloc[0]}
        for k in ('slp', 'psi850', 'vort', 'circulation', 'category'):
            if k in g:
                d[k] = g[k].values
        # translation speed (km/day) from consecutive centres
        if len(g) > 1:
            dist = _great_circle_km(g.lat.values[:-1], g.lon.values[:-1], g.lat.values[1:], g.lon.values[1:])
            dt_day = np.diff(g.time.values).astype('timedelta64[s]').astype(float) / 86400
            d['speed_km_per_day'] = dist / np.where(dt_day > 0, dt_day, np.nan)
        d['lifetime_h'] = (g.time.iloc[-1] - g.time.iloc[0]) / pd.Timedelta(hours=1)
        out[int(tid) + 1] = d
    return out
