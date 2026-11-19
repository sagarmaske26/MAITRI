"""Compare MOAAP runs R0 (defaults), R1 (thr), R2 (all) for 12 Jun - 20 Jul 2006 over India (0-35N, 60-100E).
Outputs: data/moaap_variant_compare_2006.csv and docs/figures/moaap_variants_2006_*.png"""
import sys, glob, numpy as np, pandas as pd, xarray as xr, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import paths
RUNS = {'R0 MOAAP defaults (-12/+8 hPa, -120/+80 m)': f'{R}/runs/2006_jun10_jul20',
        'R1 thresholds -2/+3 hPa, -15/+10 m': f'{R}/runs/2006_jun10_jul20_thr',
        'R2 = R1 + 1000x3000 km smoothing + front orography mask': f'{R}/runs/2006_jun10_jul20_all'}
OBJ = ['CY_Objects', 'ACY_Objects', 'CY_z500_Objects', 'ACY_z500_Objects', 'COL_Objects', 'FR_Objects', 'JET_Objects',
       'MS_Objects', 'IVT_Objects', 'AR_Objects', 'MCS_Tb_Objects', 'TC_Objects']
T0, T1 = '2006-06-12T00', '2006-07-20T18'
BOX = (60, 100, 0, 35)

def open_masks(run):
    m = xr.open_dataset(sorted(glob.glob(run + '/output/*ObjectMasks*.nc'))[0])
    lat = m['lat'].values; lon = m['lon'].values
    lat1 = lat[:, 0] if lat.ndim == 2 else lat; lon1 = lon[0, :] if lon.ndim == 2 else lon
    iy = np.where((lat1 >= BOX[2]) & (lat1 <= BOX[3]))[0]; ix = np.where((lon1 >= BOX[0]) & (lon1 <= BOX[1]))[0]
    ydim, xdim = m['CY_Objects'].dims[1], m['CY_Objects'].dims[2]
    m = m.isel({ydim: slice(iy.min(), iy.max() + 1), xdim: slice(ix.min(), ix.max() + 1)}).sel(time=slice(T0, T1))
    return m, lat1[iy.min():iy.max() + 1], lon1[ix.min():ix.max() + 1]

# LPS references (6-hourly): our v2 T42 tracks, Vishnu ERA5 moist LPS
def lps_points(df):
    df = df[(df.time >= T0) & (df.time <= T1)]
    g = df.groupby('track_id').first()
    keep = g[g.lon.between(BOX[0], BOX[1]) & g.lat.between(BOX[2], BOX[3])].index
    return df[df.track_id.isin(keep)]
ours = lps_points(pd.read_csv(f'{R}/data/lps_compare/lps_hb_t42_2006.csv', parse_dates=['time']))
vis = lps_points(pd.read_csv(f'{R}/data/vishnu_era5_moist_lps.csv', parse_dates=['time']))

zs_all = xr.open_dataset(paths.get('ERA5_SURFACE_GEOPOTENTIAL_0P25'))['z'].squeeze(drop=True)
rows, freq = [], {}
for name, run in RUNS.items():
    m, la, lo = open_masks(run)
    tm = pd.DatetimeIndex(m.time.values)
    zs = zs_all.sel(latitude=xr.DataArray(la, dims='y'), longitude=xr.DataArray(lo % 360, dims='x')).values
    row = {'run': name}
    for o in OBJ:
        if o not in m:
            continue
        a = m[o].values
        ids = np.unique(a[a > 0])
        row[f'{o}_n'] = len(ids)
        row[f'{o}_cover_%'] = round(100 * float((a > 0).mean()), 1)
        if o == 'FR_Objects':
            row['FR_over_high_ground_%'] = round(100 * float((a[:, zs > 8500] > 0).mean()), 1)
    cy = m['CY_Objects'].values
    freq[name] = (cy > 0).mean(0)
    def inside(pts):
        hit = []
        for _, p in pts.iterrows():
            if p.time not in tm:
                hit.append(False); continue
            k = tm.get_loc(p.time); i = np.abs(la - p.lat).argmin(); j = np.abs(lo - p.lon).argmin()
            hit.append(bool(cy[k, i, j] > 0))
        pts = pts.assign(hit=hit)
        per = pts.groupby('track_id').hit.sum()
        return round(100 * pts.hit.mean(), 0), int((per >= 4).sum()), len(per)
    a, b, c = inside(ours); row['our LPS points inside a MOAAP cyclone %'] = a; row['our LPS tracks inside >= 1 day'] = f'{b}/{c}'
    a, b, c = inside(vis); row['Vishnu moist LPS points inside %'] = a; row['Vishnu moist LPS tracks inside >= 1 day'] = f'{b}/{c}'
    # share of MOAAP cyclone objects that contain one of our LPS centres at some time
    with_lps = set()
    for _, p in ours.iterrows():
        if p.time in tm:
            v = cy[tm.get_loc(p.time), np.abs(la - p.lat).argmin(), np.abs(lo - p.lon).argmin()]
            if v > 0: with_lps.add(int(v))
    ncy = len(np.unique(cy[cy > 0]))
    row['MOAAP cyclones containing one of our LPS'] = f'{len(with_lps)}/{ncy}'
    rows.append(row); print(name, 'done', flush=True)
T = pd.DataFrame(rows).set_index('run').T
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
print(T.to_string())
T.to_csv(f'{R}/data/moaap_variant_compare_2006.csv')

fig, axs = plt.subplots(1, 3, figsize=(18, 6), subplot_kw=dict(projection=ccrs.PlateCarree()))
for ax, (name, f) in zip(axs, freq.items()):
    ax.set_extent([BOX[0], BOX[1], BOX[2], BOX[3]]); ax.coastlines(lw=.6); ax.add_feature(cf.BORDERS, lw=.3, ec='.5')
    mm = ax.pcolormesh(lo, la, 100 * f, cmap='Purples', vmin=0, vmax=40, transform=ccrs.PlateCarree())
    for _, t in ours.groupby('track_id'):
        ax.plot(t.lon, t.lat, color='tab:red', lw=1.5); ax.plot(t.lon.iloc[0], t.lat.iloc[0], 'o', color='tab:red', ms=4)
    for _, t in vis.groupby('track_id'):
        ax.plot(t.lon, t.lat, color='tab:blue', lw=1, ls='--')
    ax.set_title(name, fontsize=10, loc='left')
plt.colorbar(mm, ax=axs, orientation='horizontal', shrink=.5, label='% of time inside a MOAAP surface-cyclone object')
fig.suptitle('12 Jun - 20 Jul 2006. Red: our LPS (v2 T42); blue dashed: Vishnu et al. ERA5 moist LPS', x=.02, ha='left')
fig.savefig(f'{R}/docs/figures/moaap_variants_2006_cyclone_frequency.png', dpi=110, bbox_inches='tight')
print('saved')
