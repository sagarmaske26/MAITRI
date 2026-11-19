"""Check figure for each MTC that passes over 50-100E (Kushwaha et al. 2021 label), from the 1.5 deg ERA5 data used for detection: (left) 600 hPa height + vorticity at peak, with track; (right) box-mean vorticity profile."""
import sys, numpy as np, pandas as pd, xarray as xr, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams.update({'font.size': 13})
import cartopy.crs as ccrs, cartopy.feature as cf
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import mtc
D = f'{R}/data/era5_mtc_1p5'
T = pd.read_csv(f'{R}/data/mtc_tracks_2006.csv', parse_dates=['time']); T = T[T.is_mtc]; T = T[T.track_id.isin(T[T.lon.between(50, 100)].track_id.unique())]
ids = T.track_id.unique()
fig = plt.figure(figsize=(17, 6.3 * len(ids)), dpi=80)
for n, tid in enumerate(ids):
    g = T[T.track_id == tid].sort_values('time'); pk = g.loc[g.delta_xi.idxmax()]; t = pk.time; mon = f'{t.month:02d}'
    box = dict(latitude=slice(min(pk.lat - 12, g.lat.min() - 4), max(pk.lat + 12, g.lat.max() + 4)), longitude=slice(min(pk.lon - 16, g.lon.min() - 4), max(pk.lon + 16, g.lon.max() + 4)))
    op = lambda n, v: xr.open_dataset(f'{D}/{n}_1p5_2006_{mon}.nc')[v].sortby('latitude').sel(valid_time=t).sel(**box)
    z = op('geopotential', 'z').sel(pressure_level=600) / 9.80665
    u = op('u_component_of_wind', 'u'); v = op('v_component_of_wind', 'v')
    lat, lon = u.latitude.values, u.longitude.values
    xi = mtc.relative_vorticity(u.values, v.values, lat, lon)
    levs = u.pressure_level.values
    k6 = int(np.where(levs == 600)[0][0])
    ax = fig.add_axes([0.04, 1 - (n + 1) / len(ids) + 0.06 / len(ids), 0.5, 0.82 / len(ids)], projection=ccrs.PlateCarree())
    cf_ = ax.contourf(lon, lat, xi[k6] * 1e5, levels=np.arange(-6, 6.5, 1), cmap='RdBu_r', extend='both', transform=ccrs.PlateCarree())
    cs = ax.contour(z.longitude, z.latitude, z, levels=np.arange(4300, 4500, 5), colors='k', linewidths=1, transform=ccrs.PlateCarree())
    ax.clabel(cs, fmt='%d', fontsize=9)
    ax.plot(g.lon, g.lat, '-', color='#4a148c', lw=2.5, transform=ccrs.PlateCarree())
    ax.plot(pk.lon, pk.lat, 's', ms=14, mfc='#6a1b9a', mec='white', mew=2, transform=ccrs.PlateCarree())
    ax.coastlines('50m', lw=0.8); ax.add_feature(cf.BORDERS, lw=0.4)
    gl = ax.gridlines(draw_labels=True, lw=0.3, alpha=0.4); gl.top_labels = gl.right_labels = False
    plt.colorbar(cf_, ax=ax, shrink=0.8, label='600 hPa relative vorticity (10⁻⁵ s⁻¹)')
    ax.set_title(f'MTC {n + 1}: {g.time.min():%d %b} – {g.time.max():%d %b %Y}; shown: {t:%d %b %H} UTC (max Δξ)\n'
                 f'contours: 600 hPa height (m); purple: track; MTC days (12 UTC): {int(g.n_mtc_days.iloc[0])}', fontsize=13, loc='left')
    b = (np.abs(lat - pk.lat) <= 2 + 1e-6)[:, None] & (np.abs(lon - pk.lon) <= 2 + 1e-6)[None, :]   # 4 x 4 deg box [K21]
    prof = [xi[k][b].mean() * 1e5 for k in range(len(levs))]
    bx = fig.add_axes([0.66, 1 - (n + 1) / len(ids) + 0.08 / len(ids), 0.28, 0.78 / len(ids)])
    bx.plot(prof, levs, '-o', color='#4a148c', lw=2.5); bx.axvline(0, color='#999')
    bx.axhspan(500, 650, color='#e1bee7', alpha=0.5, label='mid layer (MTC peak expected here)')
    bx.axhspan(850, 1000, color='#c8e6c9', alpha=0.5, label='lower layer')
    bx.invert_yaxis(); bx.set_yscale('log'); bx.set_yticks([1000, 850, 700, 600, 500, 400, 300, 200, 100]); bx.set_yticklabels([1000, 850, 700, 600, 500, 400, 300, 200, 100])
    bx.set_xlabel('4°×4° box-mean vorticity (10⁻⁵ s⁻¹)'); bx.set_ylabel('pressure (hPa)'); bx.legend(fontsize=10, loc='lower right')
    bx.set_title(f'ξm = {pk.xi_m*1e5:.1f}, ξl = {pk.xi_l*1e5:.1f}, Δξ = {pk.delta_xi*1e5:.1f} (10⁻⁵ s⁻¹), Qm = {pk.qm:.1f} g/kg', fontsize=11.5)
fig.savefig(f'{R}/figures/mtc_check_2006.png', bbox_inches='tight'); print('saved')
