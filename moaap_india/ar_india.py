"""Atmospheric rivers over India following Mahto et al. (2023) — an India-specific replacement for MOAAP's AR step.

Source [M23]: Mahto, S. S., Nayak, M. A., Lettenmaier, D. P., & Mishra, V. (2023). Atmospheric rivers that make
landfall in India are associated with flooding. Commun. Earth Environ., 4, 120. https://doi.org/10.1038/s43247-023-00775-9
(Methods, "Identification of ARs in India", read in full.) Background method: Guan & Waliser (2015) [GW15].

Why not MOAAP's AR step: MOAAP uses a fixed IVT >= 500 kg m-1 s-1 and deletes every AR whose centroid lies within
20 deg of the equator (MOAAP/moaap/trackers/atmospheric_rivers.py:273), which removes most monsoon ARs.

Steps (all [M23] unless stated)
 1. Daily IVT = sqrt(qu^2 + qv^2) over 40-120E, 15S-40N (ERA5).
 2. Threshold per grid cell and calendar day = 85th percentile of daily IVT in a 15-day window (day-7..day+7) over the
    climatology years; cells must ALSO exceed 150 kg m-1 s-1.  [M23 used 1951-2020; we use 1980-2020, the years on
    the HPC.]  The paper writes "climatological mean IVT of a given day ... moving window of 15 days"; we read this as
    the 15-day window used for the 85th percentile (our interpretation).
 3. Contiguous clusters of selected cells; clusters with < 500 grid cells removed; clusters that do not pass over
    India's land, or are smaller than ~50,000 km2, removed. Connectivity is not stated (MATLAB Image Segmentation
    Toolbox); we use 8-neighbour, MATLAB's 2-D default (our assumption).
 4. Keep only if >= 5 % of the cluster area lies north of 20N (removes east-west monsoon moisture swells).
 5. Keep only if > 50 % of the cluster's tropical cells (20S-20N) have IVT direction > 15 deg (poleward component);
    direction = atan2(qv, |qu|) (our reading of "IVT direction more than 15 deg").
 6. Keep only if mean IVT over the Indian landmass part of the cluster > 500 kg m-1 s-1.
 7. Geometry: length > 2000 km, length/width > 2; length along the AR axis of Guan & Waliser (2015) [GW15, cited
    by M23], whose axis cells are those of maximum meridional IVT [M23]; width = area / length.
 8. Exclude clusters with circularity > 0.5 AND eccentricity < 0.5 (round, depression-like features).
    Circularity = 4*pi*A/P^2 and eccentricity of the equal-moment ellipse, in grid-cell units (as MATLAB regionprops).
India land mask: cells where IMD 0.25 deg gridded rainfall (Pai et al. 2014) has data — same 0.25 deg points as ERA5.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage
from skimage.measure import regionprops

FLOOR = 150.0
MIN_CELLS = 500
MIN_AREA_KM2 = 50_000
NORTH_FRAC = 0.05
DIR_DEG = 15.0
DIR_FRAC = 0.5
MEAN_IVT_INDIA = 500.0
MIN_LEN_KM = 2000.0
MIN_LW = 2.0
CIRC_MAX, ECC_MIN = 0.5, 0.5


def daily_threshold(ivt_years, pct=85, half_window=7):
    """85th percentile per grid cell and calendar day (1..365, leap days dropped) from a +-7-day window [M23]."""
    ivt = ivt_years.sel(time=~((ivt_years.time.dt.month == 2) & (ivt_years.time.dt.day == 29)))
    doy = (pd.DatetimeIndex(ivt.time.values).dayofyear.values
           - (pd.DatetimeIndex(ivt.time.values).is_leap_year & (pd.DatetimeIndex(ivt.time.values).month > 2)))
    out = np.empty((365,) + ivt.shape[1:], dtype='float32')
    vals = ivt.values
    for d in range(1, 366):
        dist = np.minimum(np.abs(doy - d), 365 - np.abs(doy - d))
        out[d - 1] = np.percentile(vals[dist <= half_window], pct, axis=0)
    return xr.DataArray(out, coords={'doy': np.arange(1, 366), 'latitude': ivt.latitude, 'longitude': ivt.longitude},
                        dims=('doy', 'latitude', 'longitude'), name='ivt_p85')


def india_mask(imd_file, lat, lon):
    imd = xr.open_dataset(imd_file)['RAINFALL'].sel(time=slice('2000-07-01', '2000-07-31')).notnull().any('time')
    m = imd.rename({'lat': 'latitude', 'lon': 'longitude'}).reindex(latitude=lat, longitude=lon, method='nearest',
                                                                     tolerance=0.01).fillna(False)
    return m.values.astype(bool)


def _ar_length_km(sub_lat, sub_lon, ivtn_c, mask_c):
    """AR length along the axis of Guan & Waliser (2015, sec. 3.3) [GW15], cited by [M23]:
    A, B = the two boundary cells with the largest great-circle distance; AB is cut into N segments (N = number of
    zonal or meridional grid cells between A and B, whichever is greater); in each cross-section perpendicular to AB
    the cell with maximum meridional IVT is taken [M23: "maximum meridional IVT"]; length = sum of distances between
    neighbouring axis cells, skipping steps of >= 2 grid cells [GW15].
    Simplification (ours): cross-sections are taken as strips perpendicular to AB in a local plane
    (x = lon*cos(mean lat), y = lat) instead of exact great-circle arcs."""
    from scipy.spatial import ConvexHull
    iy, ix = np.where(mask_c)
    if len(iy) < 3:
        return 0.0
    la, lo = sub_lat[iy], sub_lon[ix]
    try:
        hv = ConvexHull(np.c_[lo, la]).vertices
    except Exception:
        hv = np.arange(len(iy))
    hla, hlo = np.deg2rad(la[hv]), np.deg2rad(lo[hv])
    c = (np.sin(hla)[:, None] * np.sin(hla)[None] +
         np.cos(hla)[:, None] * np.cos(hla)[None] * np.cos(hlo[:, None] - hlo[None]))
    a, b = np.unravel_index(np.argmin(c), c.shape)          # largest distance = smallest cosine
    A, B = hv[a], hv[b]
    coslat = np.cos(np.deg2rad(la.mean()))
    x, y = lo * coslat, la
    ux, uy = x[B] - x[A], y[B] - y[A]
    L = np.hypot(ux, uy)
    if L == 0:
        return 0.0
    proj = ((x - x[A]) * ux + (y - y[A]) * uy) / L          # position along AB
    nseg = max(abs(int(ix[B]) - int(ix[A])), abs(int(iy[B]) - int(iy[A])), 1)
    seg = np.clip((proj / L * nseg).astype(int), 0, nseg - 1)
    vals = ivtn_c[iy, ix]
    axis = []
    for s_ in range(nseg):
        k = np.where(seg == s_)[0]
        if len(k):
            j = k[np.argmax(vals[k])]
            axis.append((iy[j], ix[j]))
    length = 0.0
    for (i1, j1), (i2, j2) in zip(axis[:-1], axis[1:]):
        if abs(i2 - i1) >= 2 or abs(j2 - j1) >= 2:
            continue                                         # gap of >= 2 grid cells not counted [GW15]
        p1, p2 = np.deg2rad(sub_lat[i1]), np.deg2rad(sub_lat[i2])
        cc = np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(np.deg2rad(sub_lon[j2] - sub_lon[j1]))
        length += float(np.arccos(np.clip(cc, -1, 1)) * 6371.0)
    return length


def detect_day(ivt, ivte, ivtn, thr, india, lat, lon, cell_km2):
    """All [M23] criteria for one day. Returns (label array, list of dicts with diagnostics for kept ARs)."""
    sel = (ivt > thr) & (ivt > FLOOR)
    lab, n = ndimage.label(sel, structure=np.ones((3, 3)))
    out = np.zeros_like(lab); kept = []
    lat2 = np.broadcast_to(lat[:, None], ivt.shape)
    for k, sl in enumerate(ndimage.find_objects(lab), start=1):
        m = lab[sl] == k
        ncell = int(m.sum())
        area = float(cell_km2[sl][m].sum())
        ind = india[sl] & m
        if ncell < MIN_CELLS or area < MIN_AREA_KM2 or not ind.any():
            continue
        la = lat2[sl]
        if cell_km2[sl][m & (la > 20)].sum() / area < NORTH_FRAC:
            continue
        trop = m & (np.abs(la) <= 20)
        if trop.any():
            ang = np.rad2deg(np.arctan2(ivtn[sl][trop], np.abs(ivte[sl][trop])))
            if (ang > DIR_DEG).mean() <= DIR_FRAC:
                continue
        mean_india = float(ivt[sl][ind].mean())
        if mean_india <= MEAN_IVT_INDIA:
            continue
        length = _ar_length_km(lat[sl[0]], lon[sl[1]], ivtn[sl], m)
        width = area / length if length > 0 else np.inf
        if length <= MIN_LEN_KM or length / width <= MIN_LW:
            continue
        rp = regionprops(m.astype(np.uint8))[0]
        circ = 4 * np.pi * rp.area / rp.perimeter ** 2 if rp.perimeter > 0 else 1.0
        if circ > CIRC_MAX and rp.eccentricity < ECC_MIN:
            continue
        out[sl][m] = len(kept) + 1
        kept.append(dict(n_cells=ncell, area_km2=area, length_km=length, lw_ratio=length / width,
                         mean_ivt_india=mean_india, circularity=circ, eccentricity=float(rp.eccentricity)))
    return out, kept


def detect_ars(ds_days, thr_doy, india):
    """ds_days: daily ivt/ivte/ivtn (time, latitude, longitude). Returns AR label array and a table of ARs."""
    lat, lon = ds_days.latitude.values, ds_days.longitude.values
    dl = abs(lat[1] - lat[0]); dn = abs(lon[1] - lon[0])
    cell_km2 = (111.2 * dl) * (111.2 * dn * np.cos(np.deg2rad(lat)))[:, None] * np.ones((1, len(lon)))
    labs, rows = [], []
    for t in pd.DatetimeIndex(ds_days.time.values):
        d = ds_days.sel(time=t)
        doy = min(t.dayofyear - (1 if (t.is_leap_year and t.month > 2) else 0), 365)
        lab, kept = detect_day(d.ivt.values, d.ivte.values, d.ivtn.values, thr_doy.sel(doy=doy).values,
                               india, lat, lon, cell_km2)
        labs.append(lab)
        rows += [dict(time=t, ar=i + 1, **k) for i, k in enumerate(kept)]
    da = xr.DataArray(np.stack(labs).astype('int16'), coords=ds_days.ivt.coords, dims=ds_days.ivt.dims, name='AR_India')
    return da, pd.DataFrame(rows)
