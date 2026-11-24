"""India overlay animation: rain + MOAAP objects + MISO bands + LPS tracks (+ MTC when available) + MISO phase diagram.

usage: make_overlay.py RUN_DIR YEAR START END STEP_HOURS OUT_NAME [--mtc MTC_FILE]
  RUN_DIR  : MOAAP run folder (output/*ObjectMasks*.nc and input_PR.nc)
  YEAR     : season of data/miso_layer_YEAR.nc
Writes RUN_DIR/OUT_NAME.gif and RUN_DIR/OUT_NAME.html (the html plays the gif in a browser).
"""
import sys, glob, io, base64, argparse, pickle, numpy as np, pandas as pd, xarray as xr, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 14, 'hatch.linewidth': 1.4})
import cartopy.crs as ccrs, cartopy.feature as cf
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap, BoundaryNorm
from PIL import Image

R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
sys.path.insert(0, R)
from moaap_india import lps

ap = argparse.ArgumentParser()
ap.add_argument('run'); ap.add_argument('year', type=int); ap.add_argument('start'); ap.add_argument('end')
ap.add_argument('step', type=int); ap.add_argument('name'); ap.add_argument('--mtc', default=None)
ap.add_argument('--ext', default='58,106,0,40')
ap.add_argument('--lps-hb', default=None, help='data/lps_hb_tracks_YEAR.csv (our Hurley & Boos 2015 tracker)')
ap.add_argument('--ar', default=None, help='data/ar_india_YEAR.nc (Mahto et al. 2023 India ARs)')
ap.add_argument('--lps', default=None, help='data/lps_vishnu_tracks_YEAR.csv (Vishnu et al. 2020 method; scripts/export_vishnu_tracks.py)')
a = ap.parse_args()
ext = [float(x) for x in a.ext.split(',')]
times = pd.date_range(a.start, a.end, freq=f'{a.step}h')

m = xr.open_dataset(sorted(glob.glob(a.run + '/output/*ObjectMasks*.nc'))[0])
pr = xr.open_dataset(a.run + '/input_PR.nc')
ML = xr.open_dataset(f'{R}/data/miso_layer_{a.year}.nc')
if a.year <= 2020:
    idx = pd.read_csv('/scratch/deleted_monthly/sagar/data_whiplash/miso_index_official.csv', parse_dates=['date']).set_index('date'); IDXLAB = 'IITM index'
else:
    idx = pd.read_csv(f'{R}/data/miso_index_gpcp.csv', parse_dates=['date']).set_index('date'); IDXLAB = 'GPCP reproduction of IITM index'

lon, lat = np.array(m['lon']), np.array(m['lat'])
LON = ((lon + 180) % 360) - 180
jj = np.where((LON[0] >= ext[0] - 3) & (LON[0] <= ext[1] + 3))[0]
ii = np.where((lat[:, 0] >= ext[2] - 3) & (lat[:, 0] <= ext[3] + 3))[0]
sl = (slice(ii.min(), ii.max() + 1), slice(jj.min(), jj.max() + 1))
lon, lat = LON[sl], lat[sl]

STYLE = [  # (MOAAP variable, label, colour, linestyle, width)
    ('CY_Objects', 'MOAAP surface cyclones', 'k', '-', 1.8),
    ('ACY_Objects', 'surface anticyclones', '#ff7f00', '-', 1.4),
    ('CY_z500_Objects', 'MOAAP 500 hPa cyclones', 'k', '--', 1.8),
    ('ACY_z500_Objects', '500 hPa anticyclones', '#ff7f00', '--', 1.4),
    ('COL_Objects', 'cut-off lows', '#e7298a', '-', 1.6),
    ('MS_Objects', 'moisture streams', '#fb9a99', '-', 1.1),
    ('IVT_Objects', 'IVT objects', '#fb6a4a', '-', 1.1),
    ('AR_Objects', 'atmospheric rivers', '#cb181d', '-', 2.2),
    ('JET_Objects', 'jets (200 hPa)', '#7b1fa2', '-', 1.6),
    ('MCS_Tb_Objects', 'MCS (organised storms)', '#2e7d32', '-', 1.8),
    ('TC_Objects', 'MOAAP tropical cyclones', '#00acc1', '-', 2.6),
    ('Kelvin_Objects', 'Kelvin waves', '#1565c0', ':', 2.4),
    ('ER_Objects', 'equatorial Rossby waves', '#6d4c41', ':', 2.4),
    ('MRG_Objects', 'mixed Rossby-gravity waves', '#ef6c00', ':', 2.4),
    ('IGW_Objects', 'inertia-gravity waves', '#ad1457', ':', 2.4),
    ('EIG0_Objects', 'eastward inertia-gravity waves', '#283593', ':', 2.4),
]
STYLE = [s for s in STYLE if s[0] in m]
MASK = {s[0]: m[s[0]].sel(time=times).isel({m[s[0]].dims[1]: sl[0], m[s[0]].dims[2]: sl[1]}).values for s in STYLE}
PRA = pr['PR'].sel(time=times).isel(y=sl[0], x=sl[1]).values
inbox = (lon >= ext[0]) & (lon <= ext[1]) & (lat >= ext[2]) & (lat <= ext[3])
LEG = [s for s in STYLE if (MASK[s[0]][:, inbox] > 0).any()]

# MISO: daily rain + objects, nearest day for each frame
MR = ML['miso_rain'].sel(time=times.normalize()).values
MWET = ML['MISO_wet_Objects'].sel(time=times.normalize()).values
MDRY = ML['MISO_dry_Objects'].sel(time=times.normalize()).values
mlat, mlon = ML.lat.values, ML.lon.values

# LPS: our Hurley & Boos (2015) tracker when given (primary); Hunt et al. catalogue (to 2019) for comparison
HUNT = None
if a.year <= 2019:
    hunt = lps.read_hunt('/scratch/deleted_monthly/sagar/raw_datasets/LPS_tracks_Hunt2021/lps-tracks_v2.1.2_1979-2019.csv')
    HUNT = lps.select(hunt, times[0], times[-1], box=(ext[0], ext[1], ext[2], ext[3]))
DEP = set()
if a.lps:   # Vishnu et al. (2020) tracker, verified against their ERA5 catalogue (methodology/LPS.md)
    H = pd.read_csv(a.lps, parse_dates=['time'])
    H = H[(H.time >= times[0] - pd.Timedelta(days=3)) & (H.time <= times[-1])]
    DEP = set(H[H.depression].track_id)
    H = H[['track_id', 'time', 'lat', 'lon']]
    HUNT = None
    LPSLAB = 'LPS (Vishnu et al. 2020): L low, D depression'
elif a.lps_hb:
    H = pd.read_csv(a.lps_hb, parse_dates=['time'])[['track_id', 'time', 'lat', 'lon']]
    H = H[(H.time >= times[0] - pd.Timedelta(days=3)) & (H.time <= times[-1])]
    LPSLAB = 'LPS centre + track (Hurley & Boos 2015 method)'
else:
    H, HUNT, LPSLAB = HUNT, None, 'LPS centre + track (Hunt et al. catalogue)'
HI = lps.interpolate_tracks(H, times)
# India ARs (Mahto et al. 2023), daily masks on 0.25 deg
ARM = None
if a.ar:
    ard = xr.open_dataset(a.ar)['AR_India']
    ARM = ard.reindex(time=times.normalize()).fillna(0).values
    arlat, arlon = ard.latitude.values, ard.longitude.values

# MTC (optional): DataFrame with track_id,time,lon,lat
MT = MTI = None
if a.mtc:
    MT = pd.read_csv(a.mtc, parse_dates=['time'])
    if 'is_mtc' in MT:
        MT = MT[MT.is_mtc]          # only tracks that meet the Kushwaha et al. MTC structure for >= 2 days
    MT = MT[(MT.time >= times[0] - pd.Timedelta(days=3)) & (MT.time <= times[-1])]
    MTI = lps.interpolate_tracks(MT, times)

LPSNOTE = ('LPS: Vishnu et al. (2020) algorithm (850 hPa streamfunction, TempestExtremes), ERA5 0.25° 6-hourly, moist LPS only; '
           '\n     reproduces their ERA5 catalogue (CSI 0.90–1.00, 2000–2006).') if a.lps else \
    ('LPS: our tracker, Hurley & Boos (2015) criteria, ERA5 0.75°' + (' (dotted: Hunt et al. catalogue).' if HUNT is not None else '.')) if a.lps_hb \
    else 'LPS: Hunt et al. track catalogue (6-hourly, interpolated).'
ARNOTE = ' India ARs: Mahto et al. (2023) criteria, ERA5 daily IVT.' if ARM is not None else ''
RAIN_LEVELS = [0.5, 1, 2, 5, 10, 20, 50]
RAIN_CMAP = ListedColormap(['#c7e9f1', '#8ccfe3', '#4ba3d3', '#2171b5', '#0b4a8f', '#08255c', '#d6338a'])
RAIN_NORM = BoundaryNorm(RAIN_LEVELS, RAIN_CMAP.N, extend='max')
ang = np.arctan2(idx.MISO2, idx.MISO1)
ph_pos = {p: (np.cos(q) * 3.3, np.sin(q) * 3.3) for p, q in
          ((p, np.angle(np.exp(1j * ang[idx.MISO_Phase == p]).mean())) for p in range(1, 9))}
traj = idx.loc[times[0].normalize() - pd.Timedelta(days=10): times[-1].normalize()]


def render(it):
    t = times[it]
    fig = plt.figure(figsize=(18, 11.5), dpi=70)
    ax = fig.add_axes([0.035, 0.25, 0.6, 0.66], projection=ccrs.PlateCarree())
    ax.set_extent(ext, ccrs.PlateCarree())
    ax.add_feature(cf.LAND.with_scale('50m'), facecolor='#f7f2e4', zorder=0)
    ax.add_feature(cf.OCEAN.with_scale('50m'), facecolor='#d3e4f1', zorder=0)
    pm = ax.pcolormesh(lon, lat, np.ma.masked_less(PRA[it], 0.5), cmap=RAIN_CMAP, norm=RAIN_NORM,
                       transform=ccrs.PlateCarree(), shading='auto', zorder=1)
    # MISO wet / dry band objects (tracked), drawn with hatching
    for obj, hatch, col in ((MWET[it], '//', '#00695c'), (MDRY[it], '..', '#8d6e63')):
        b = (obj > 0).astype(float)
        if b.any():
            cs = ax.contourf(mlon, mlat, b, levels=[0.5, 1.5], colors='none', hatches=[hatch], transform=ccrs.PlateCarree(), zorder=2)
            for c in getattr(cs, 'collections', [cs]): c.set_edgecolor(col)
            ax.contour(mlon, mlat, b, levels=[0.5], colors=col, linestyles='solid', linewidths=2.6, transform=ccrs.PlateCarree(), zorder=2)
    ax.plot([60.5, 95.5, 95.5, 60.5, 60.5], [-12.5, -12.5, 30.5, 30.5, -12.5], color='#00695c', lw=1.1,
            ls=(0, (6, 3)), transform=ccrs.PlateCarree(), zorder=3)
    ax.coastlines('50m', color='#5a5a5a', lw=0.7, zorder=3)
    ax.add_feature(cf.BORDERS.with_scale('50m'), lw=0.5, edgecolor='#8a8a8a', zorder=3)
    gl = ax.gridlines(draw_labels=True, lw=0.3, alpha=0.4, color='#999999'); gl.top_labels = gl.right_labels = False
    gl.xlabel_style = gl.ylabel_style = {'size': 14}
    for v, lab, c, ls, w in STYLE:
        b = MASK[v][it] > 0
        if b.any():
            ax.contour(lon, lat, b.astype(float), levels=[0.5], colors=c, linestyles=ls, linewidths=w, transform=ccrs.PlateCarree(), zorder=4)
    if ARM is not None and (ARM[it] > 0).any():
        ax.contour(arlon, arlat, (ARM[it] > 0).astype(float), levels=[0.5], colors='#c62828', linestyles='-', linewidths=3.2,
                   transform=ccrs.PlateCarree(), zorder=5)
    if HUNT is not None:
        for tid, g in HUNT.groupby('track_id'):
            past = g[g.time <= t]
            if len(past) and t <= g.time.max():
                ax.plot(past.lon, past.lat, ':', color='#7f0000', lw=1.6, transform=ccrs.PlateCarree(), zorder=6)
    # LPS: past track (line) + current centre (big symbol)
    for tid, g in H.groupby('track_id'):
        past = g[g.time <= t]
        if len(past) and (t - past.time.max()) <= pd.Timedelta(hours=6) and t <= g.time.max():
            ax.plot(past.lon, past.lat, '-', color='#b71c1c', lw=3.6 if tid in DEP else 2.4, transform=ccrs.PlateCarree(), zorder=6)
    now = HI[HI.time == t]
    now = now[now.lon.between(ext[0], ext[1]) & now.lat.between(ext[2], ext[3])]   # label only centres on the map
    ax.plot(now.lon, now.lat, 'o', ms=17, mfc='#b71c1c', mec='white', mew=2, transform=ccrs.PlateCarree(), zorder=7)
    for r in now.itertuples():
        ax.text(r.lon + 0.9, r.lat + 0.6, 'D' if r.track_id in DEP else 'L', color='#b71c1c', fontsize=17, fontweight='bold', transform=ccrs.PlateCarree(), zorder=7, clip_on=True)
    if MTI is not None:
        for tid, g in MT.groupby('track_id'):
            past = g[g.time <= t]
            if len(past) and t <= g.time.max():
                ax.plot(past.lon, past.lat, '--', color='#4a148c', lw=2.4, transform=ccrs.PlateCarree(), zorder=6)
        nowm = MTI[MTI.time == t]
        nowm = nowm[nowm.lon.between(ext[0], ext[1]) & nowm.lat.between(ext[2], ext[3])]
        ax.plot(nowm.lon, nowm.lat, 's', ms=15, mfc='#6a1b9a', mec='white', mew=2, transform=ccrs.PlateCarree(), zorder=7)
        for r in nowm.itertuples():
            ax.text(r.lon + 0.9, r.lat - 1.6, 'M', color='#4a148c', fontsize=16, fontweight='bold', transform=ccrs.PlateCarree(), zorder=7, clip_on=True)
    day = idx.loc[t.normalize()]
    ax.set_title(f"{t:%d %b %Y  %H:%M} UTC    MISO phase {int(day.MISO_Phase)}, amplitude {day.amplitude:.1f}",
                 fontsize=20, fontweight='bold', loc='left')
    cax = fig.add_axes([0.09, 0.19, 0.48, 0.016])
    fig.colorbar(pm, cax=cax, orientation='horizontal', extend='max').set_label('Rainfall (mm per hour), ERA5', size=14)

    pax = fig.add_axes([0.70, 0.56, 0.25, 0.35])
    th = np.linspace(0, 2 * np.pi, 200); pax.plot(np.cos(th), np.sin(th), color='#999', lw=1)
    for k in range(8):
        q = np.deg2rad(22.5 + 45 * k); pax.plot([np.cos(q), 4 * np.cos(q)], [np.sin(q), 4 * np.sin(q)], color='#ccc', lw=0.8)
    for ph, (x, y) in ph_pos.items(): pax.text(x, y, str(ph), ha='center', va='center', fontsize=13, color='#555', fontweight='bold')
    seen = traj.loc[:t.normalize()]
    pax.plot(traj.MISO1, traj.MISO2, color='#ddd', lw=1.5)
    pax.plot(seen.MISO1, seen.MISO2, color='#00695c', lw=2.2, marker='o', ms=3.5)
    pax.plot(day.MISO1, day.MISO2, 'o', color='#d84315', ms=13, zorder=5)
    pax.set_xlim(-4, 4); pax.set_ylim(-4, 4); pax.set_aspect('equal'); pax.set_xlabel('MISO1'); pax.set_ylabel('MISO2')
    pax.set_title(f'MISO phase diagram ({IDXLAB})\nred dot = today, inside circle = weak', fontsize=13)

    hand = [Line2D([], [], color='#b71c1c', marker='o', ms=12, mfc='#b71c1c', mec='white', lw=2.4, label=LPSLAB)]
    if HUNT is not None: hand.append(Line2D([], [], color='#7f0000', ls=':', lw=1.6, label='LPS track, Hunt et al. catalogue (comparison)'))
    if ARM is not None: hand.append(Line2D([], [], color='#c62828', lw=3.2, label='India AR (Mahto et al. 2023 criteria)'))
    if MTI is not None:
        hand.append(Line2D([], [], color='#4a148c', marker='s', ms=11, mfc='#6a1b9a', mec='white', lw=2.4, ls='--', label='MTC centre + track'))
    hand += [Patch(facecolor='none', edgecolor='#00695c', hatch='//', lw=2.4, label='MISO wet band (tracked object)'),
             Patch(facecolor='none', edgecolor='#8d6e63', hatch='..', lw=2.4, label='MISO dry band (tracked object)'),
             Line2D([], [], color='#00695c', lw=1.1, ls=(0, (6, 3)), label='MISO index domain')]
    hand += [Line2D([], [], color=c, ls=ls, lw=w + 1, label=lab) for _, lab, c, ls, w in LEG]
    fig.legend(handles=hand, loc='upper left', bbox_to_anchor=(0.665, 0.505), fontsize=11, frameon=False, ncol=1)
    fig.text(0.035, 0.015, 'MOAAP (Prein et al. 2023) on ERA5 hourly 0.25°. MISO: GPCP 25–90-day rain regressed on the IITM MISO index '
             '(Suhas et al. 2013),\nwet/dry bands: beyond ±1σ of JJAS 25–90-day rain (Zhang & Ling 2017), ≥3×10⁵ km² (Kerns & Chen 2016), ≥3 days (Rajeevan et al. 2010).\n' + LPSNOTE + ARNOTE + '\nMTC: Kushwaha et al. (2021) detection and MTC label, Kushwaha et al. (2023) tracking; ERA5 6-hourly, 1.5°, 1000–100 hPa.',
             fontsize=11.5, color='#555')
    b = io.BytesIO(); fig.savefig(b, format='png'); plt.close(fig)
    return b.getvalue()


if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(24) as pool:
        pngs = pool.map(render, range(len(times)))
    rgb = [Image.open(io.BytesIO(x)).convert('RGB') for x in pngs]
    W, Hh = rgb[0].size; strip = Image.new('RGB', (W, Hh * 4))
    for k, j in enumerate(np.linspace(0, len(rgb) - 1, 4).astype(int)): strip.paste(rgb[j], (0, Hh * k))
    pal = strip.quantize(colors=255, method=Image.MEDIANCUT)
    frames = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in rgb]
    out = f'{a.run}/{a.name}.gif'
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=300, loop=0)
    rgb[len(rgb) // 2].save(f'{a.run}/{a.name}_midframe.png')
    b64 = base64.b64encode(open(out, 'rb').read()).decode()
    open(f'{a.run}/{a.name}.html', 'w').write(
        '<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        f'<title>MOAAP India Overlay</title><style>body{{margin:0;background:#fff;font-family:system-ui,sans-serif;text-align:center}}'
        f'img{{max-width:100%;height:auto}}p{{margin:8px 16px;font-size:15px}}</style></head><body><p><b>{a.name}</b></p>'
        f'<img src="data:image/gif;base64,{b64}" alt="India overlay animation"></body></html>')
    print('legend:', [s[1] for s in LEG], '| LPS tracks:', H.track_id.nunique(), '| saved', out, len(frames), 'frames', flush=True)
