"""Teaching figures: how the MISO layer is built and tracked, step by step, on real 2006 data.
Writes figures to docs/teach_miso/ and docs/teach_miso/MISO_step_by_step.html."""
import sys, os, base64, pickle, numpy as np, pandas as pd, xarray as xr, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf
from scipy import ndimage
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import miso
OUT = f'{R}/docs/teach_miso'; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size': 12})
Y = 2006; PLAT, PLON = 20.5, 79.5          # example point: central India
DAY = pd.Timestamp('2006-06-25')
EXT = [55, 105, -15, 35]

# ---------- data
pr = miso.read_gpcp_1dd('/scratch/deleted_monthly/sagar/raw_datasets/GPCP_1DD_v1.3', box=(55, 105, -15, 35))
pr = pr.interpolate_na('time', limit=5)
doy = pr.time.dt.dayofyear
clim = pr.groupby(doy).mean()
f = np.fft.rfft(clim.fillna(0).values, axis=0); f[4:] = 0
clim_s = xr.DataArray(np.fft.irfft(f, n=clim.sizes['dayofyear'], axis=0), coords=clim.coords)
anom = (pr.groupby(doy) - clim_s).drop_vars('dayofyear').fillna(0)
filt = miso.bandpass_anomaly(pr)
L = xr.open_dataset(f'{R}/data/miso_layer_{Y}.nc')
idx = miso.read_miso_index('/scratch/deleted_monthly/sagar/data_whiplash/miso_index_official.csv')
ch = pickle.load(open(f'{R}/data/miso_objects_{Y}.pkl', 'rb'))
pt = lambda da: da.sel(lat=PLAT, lon=PLON, method='nearest')
yr = slice(f'{Y}-01-01', f'{Y}-12-31'); ss = slice(f'{Y}-05-01', f'{Y}-10-31')
figs = []
def save(fig, name):
    p = f'{OUT}/{name}.png'; fig.savefig(p, dpi=110, bbox_inches='tight'); plt.close(fig); figs.append(p)
def mapax(ax, title):
    ax.set_extent(EXT); ax.coastlines(lw=.6); ax.add_feature(cf.BORDERS, lw=.3, ec='.5'); ax.set_title(title, fontsize=11, loc='left')
    ax.plot([60.5, 95.5, 95.5, 60.5, 60.5], [-12.5, -12.5, 30.5, 30.5, -12.5], 'k--', lw=.8)

# ---------- 1 raw rain and climatology
fig, axs = plt.subplots(2, 1, figsize=(12, 6.5), sharex=True)
r = pt(pr.sel(time=yr)); c = clim_s.sel(lat=PLAT, lon=PLON, method='nearest')
cdays = pd.DatetimeIndex(r.time.values).dayofyear
axs[0].bar(r.time.values, r.values, width=1, color='tab:blue', alpha=.6, label='rain that day (GPCP)')
axs[0].plot(r.time.values, c.sel(dayofyear=cdays).values, 'k', lw=2.5, label='normal rain for that date (1997-2020 average, smoothed)')
axs[0].set_ylabel('mm/day'); axs[0].legend(frameon=False, loc='upper left'); axs[0].set_title(f'Step 1 — one point in central India ({PLAT}N, {PLON}E), year {Y}', loc='left')
a = pt(anom.sel(time=yr))
axs[1].bar(a.time.values, a.values, width=1, color=np.where(a.values > 0, 'tab:blue', 'tab:brown'))
axs[1].axhline(0, color='k', lw=.8); axs[1].set_ylabel('mm/day'); axs[1].set_title('anomaly = rain that day minus normal (blue wetter, brown drier than normal)', loc='left', fontsize=11)
save(fig, 'step1_anomaly')

# ---------- 2 band-pass filter
fig, ax = plt.subplots(1, 1, figsize=(12, 4.2))
a = pt(anom.sel(time=ss)); fl = pt(filt.sel(time=ss))
ax.bar(a.time.values, a.values, width=1, color='0.75', label='anomaly (from step 1)')
ax.plot(fl.time.values, fl.values, color='tab:green', lw=3, label='after the 25-90-day filter')
ax.axhline(0, color='k', lw=.8); ax.set_ylabel('mm/day'); ax.legend(frameon=False, loc='upper left')
ax.set_title('Step 2 — keep only ups and downs lasting 25-90 days (same point, May-Oct 2006)', loc='left')
save(fig, 'step2_filter')

# ---------- 3 Hovmoller of filtered rain
def hov(da, ax, title, vmax=8):
    h = da.sel(lon=slice(70, 90), lat=slice(-12, 30)).mean('lon').sel(time=ss)
    m = ax.pcolormesh(h.time.values, h.lat.values, h.values.T, cmap='BrBG', vmin=-vmax, vmax=vmax, shading='auto')
    ax.set_ylabel('latitude (°N)'); ax.set_title(title, loc='left', fontsize=11); return m
fig, ax = plt.subplots(1, 1, figsize=(12, 4.5))
m = hov(filt, ax, 'Step 2b — filtered rain, averaged over 70-90E, every latitude (y) and day (x)')
ax.annotate('wet band moving north', xy=(pd.Timestamp('2006-06-28'), 15), xytext=(pd.Timestamp('2006-07-25'), -8),
            arrowprops=dict(arrowstyle='->', lw=2), fontsize=12)
plt.colorbar(m, ax=ax, label='mm/day (green wet, brown dry)'); save(fig, 'step2b_hovmoller')

# ---------- 4 MISO index
fig = plt.figure(figsize=(13, 4.5)); g = fig.add_gridspec(1, 3)
ax = fig.add_subplot(g[0, :2]); d = idx.loc[f'{Y}-05-01':f'{Y}-10-31']
ax.plot(d.index, d.MISO1, label='MISO1', lw=2); ax.plot(d.index, d.MISO2, label='MISO2', lw=2); ax.axhline(0, color='k', lw=.8)
ax.axvline(DAY, color='r', ls=':'); ax.legend(frameon=False); ax.set_title('Step 3a — the MISO index (IITM, Suhas et al. 2013): two numbers per day', loc='left', fontsize=11)
ax2 = fig.add_subplot(g[0, 2]); dd = d.loc[f'{Y}-06-01':f'{Y}-09-30']
ax2.plot(dd.MISO1, dd.MISO2, '-', color='0.5'); sc = ax2.scatter(dd.MISO1, dd.MISO2, c=np.arange(len(dd)), cmap='viridis', s=12)
ax2.plot(d.loc[DAY, 'MISO1'], d.loc[DAY, 'MISO2'], 'ro', ms=9); ax2.add_patch(plt.Circle((0, 0), 1, fill=False))
ax2.set_xlim(-4, 4); ax2.set_ylim(-4, 4); ax2.set_aspect('equal'); ax2.set_xlabel('MISO1'); ax2.set_ylabel('MISO2')
ax2.set_title('same two numbers as a point:\ngoing round = one MISO cycle', fontsize=10)
save(fig, 'step3a_index')

# ---------- 5 regression maps
fig, axs = plt.subplots(1, 3, figsize=(16, 5), subplot_kw=dict(projection=ccrs.PlateCarree()))
for ax, v, t in [(axs[0], L.regA, 'map A: rain pattern that goes with MISO1 = +1'), (axs[1], L.regB, 'map B: rain pattern that goes with MISO2 = +1')]:
    m = ax.pcolormesh(L.lon, L.lat, v, cmap='BrBG', vmin=-4, vmax=4, transform=ccrs.PlateCarree()); mapax(ax, t)
plt.colorbar(m, ax=axs[:2], orientation='horizontal', shrink=.6, label='mm/day per unit of index')
m = axs[2].pcolormesh(L.lon, L.lat, L.R2, cmap='Purples', vmin=0, vmax=.6, transform=ccrs.PlateCarree()); mapax(axs[2], 'how much of the filtered rain the index explains (R²)')
plt.colorbar(m, ax=axs[2], orientation='horizontal', shrink=.8)
fig.suptitle('Step 3b — learn the two patterns from 23 summers (JJAS 1998-2020). Dashed box = MISO index region', x=.02, ha='left')
save(fig, 'step3b_maps')

# ---------- 6 recipe for one day
m1, m2 = idx.loc[DAY, 'MISO1'], idx.loc[DAY, 'MISO2']
fig, axs = plt.subplots(1, 3, figsize=(16, 5), subplot_kw=dict(projection=ccrs.PlateCarree()))
for ax, v, t in [(axs[0], L.regA * m1, f'A × MISO1  (MISO1 = {m1:.2f})'), (axs[1], L.regB * m2, f'B × MISO2  (MISO2 = {m2:.2f})'),
                 (axs[2], L.miso_rain.sel(time=DAY), '= MISO rain on this day')]:
    mm = ax.pcolormesh(L.lon, L.lat, v, cmap='BrBG', vmin=-6, vmax=6, transform=ccrs.PlateCarree()); mapax(ax, t)
plt.colorbar(mm, ax=axs, orientation='horizontal', shrink=.5, label='mm/day')
fig.suptitle(f'Step 4 — build the MISO rain map for {DAY:%d %b %Y}: add the two patterns, weighted by that day\'s index', x=.02, ha='left')
save(fig, 'step4_recipe')

# ---------- 7 what is kept
fig, axs = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
hov(filt, axs[0], 'filtered rain (step 2): MISO + other things (MJO, local noise)')
m = hov(L.miso_rain, axs[1], 'MISO rain (step 4): only the part that moves with the MISO index')
plt.colorbar(m, ax=axs, label='mm/day', shrink=.7); fig.suptitle('Step 4b — before / after: 70-90E average', x=.02, ha='left')
save(fig, 'step4b_kept')

# ---------- 8 threshold
sig = L.sigma_filtered_jjas; mr = L.miso_rain.sel(time=DAY)
inside = (L.lon >= 60.5) & (L.lon <= 95.5) & (L.lat >= -12.5) & (L.lat <= 30.5)
wetm = (mr >= sig) & inside; drym = (mr <= -sig) & inside
fig, axs = plt.subplots(1, 3, figsize=(16, 5), subplot_kw=dict(projection=ccrs.PlateCarree()))
m = axs[0].pcolormesh(L.lon, L.lat, sig, cmap='viridis', vmin=0, vmax=8, transform=ccrs.PlateCarree()); mapax(axs[0], 'σ: how big MISO-type swings usually are\nat each place (JJAS 1998-2020)')
plt.colorbar(m, ax=axs[0], orientation='horizontal', shrink=.8, label='mm/day')
m = axs[1].pcolormesh(L.lon, L.lat, mr / sig, cmap='BrBG', vmin=-2, vmax=2, transform=ccrs.PlateCarree()); mapax(axs[1], f'MISO rain ÷ σ on {DAY:%d %b}')
plt.colorbar(m, ax=axs[1], orientation='horizontal', shrink=.8, label='in units of σ')
axs[2].pcolormesh(L.lon, L.lat, np.where(wetm, 1, np.where(drym, -1, np.nan)), cmap='BrBG', vmin=-1.5, vmax=1.5, transform=ccrs.PlateCarree())
mapax(axs[2], 'cells kept: ≥ +1σ wet (green), ≤ -1σ dry (brown),\nonly inside the MISO region')
fig.suptitle('Step 5 — threshold: a cell is part of a band only if it is unusually wet or dry for that place', x=.02, y=1.06, ha='left')
save(fig, 'step5_threshold')

# ---------- 9 size filter
lat, lon = L.lat.values, L.lon.values
cell = (111.2) * (111.2 * np.cos(np.deg2rad(lat)))[:, None] * np.ones((1, len(lon)))
lab, n = ndimage.label(wetm.values, structure=ndimage.generate_binary_structure(2, 1))
fig, ax = plt.subplots(1, 1, figsize=(8, 6.5), subplot_kw=dict(projection=ccrs.PlateCarree())); mapax(ax, '')
for k in range(1, n + 1):
    o = lab == k; area = cell[o].sum(); big = area >= 3e5
    ax.pcolormesh(lon, lat, np.where(o, 1, np.nan), cmap='Greens' if big else 'Greys', vmin=0, vmax=1.3, transform=ccrs.PlateCarree())
    yy, xx = np.argwhere(o).mean(0)
    ax.text(lon[int(round(xx))], lat[int(round(yy))], f'{area/1e5:.1f}', ha='center', fontsize=11, weight='bold', color='k' if big else 'r')
ax.set_title(f'Step 6 — group touching cells into blobs ({DAY:%d %b}); numbers = area in 100,000 km²\n'
             'green = big enough (≥ 3 = 300,000 km², Kerns & Chen), grey = too small, dropped', loc='left', fontsize=11)
save(fig, 'step6_size')

# ---------- 10 linking
wet = L.MISO_wet_Objects
days = [DAY + pd.Timedelta(days=k) for k in (-4, -2, 0, 2, 4)]
fig, ax = plt.subplots(1, 1, figsize=(8, 6.5), subplot_kw=dict(projection=ccrs.PlateCarree())); mapax(ax, '')
cols = plt.cm.plasma(np.linspace(0, .85, len(days)))
for d_, c_ in zip(days, cols):
    o = (wet.sel(time=d_) > 0).astype(float)
    ax.contour(lon, lat, o, levels=[.5], colors=[c_], linewidths=2.5, transform=ccrs.PlateCarree())
    yy, xx = np.argwhere(o.values > 0).mean(0) if (o.values > 0).any() else (np.nan, np.nan)
    if np.isfinite(yy):
        ax.plot(lon[int(round(xx))], lat[int(round(yy))], 'o', color=c_, ms=9); ax.text(lon[int(round(xx))] + 1, lat[int(round(yy))], f'{d_:%d %b}', color=c_, fontsize=11, weight='bold')
ax.set_title('Step 7 — link day to day: a blob today belongs to yesterday\'s band if they overlap ≥ 50 %\n'
             '(outlines every 2nd day; dots = centre of the band) — the band walks north', loc='left', fontsize=11)
save(fig, 'step7_link')

# ---------- 11 final
fig, ax = plt.subplots(1, 1, figsize=(12, 5))
m = hov(L.miso_rain, ax, 'Step 8 — the result: tracked bands (lines = centre latitude, label = speed)')
for kind, col in (('wet', 'darkgreen'), ('dry', 'saddlebrown')):
    for k, c_ in ch[kind].items():
        t = pd.DatetimeIndex(c_['times']); la = c_['track'][:, 0]
        if t[0] > pd.Timestamp(f'{Y}-10-31') or t[-1] < pd.Timestamp(f'{Y}-05-01'): continue
        ax.plot(t, la, color=col, lw=3); ax.text(t[len(t)//2], la[len(t)//2] + 1.5, f"{c_['northward_speed_deg_per_day']:+.1f}°/d", color=col, fontsize=10, weight='bold')
plt.colorbar(m, ax=ax, label='MISO rain mm/day'); save(fig, 'step8_result')

# ---------- HTML
TXT = {
 'step1_anomaly': ('What is this?', 'Every day has some rain. But June always rains more than April, so raw rain mostly shows the season. '
                   'We first subtract the <b>normal rain for that date</b> (the black line: the 1997-2020 average for each calendar day, smoothed). '
                   'What is left (bottom) is the <b>anomaly</b>: was today wetter (blue) or drier (brown) than normal?'),
 'step2_filter':  ('Why a filter?', 'The anomaly jumps up and down every few days (single storms) and also drifts slowly over whole seasons. '
                   'MISO is the in-between rhythm: <b>wet spells and dry spells that come and go every 25-90 days</b> (active and break spells). '
                   'The filter (Lanczos band-pass, Duchon 1979) keeps only that rhythm: the green line. Grey bars = everything; green = only the 25-90-day part.'),
 'step2b_hovmoller': ('Seeing it move', 'Now do the same at every latitude, average across India (70-90E) and stack the days left to right. '
                   'Each green stripe slanting upward is a <b>wet band moving north</b> from the equator towards India — this northward march is the MISO.'),
 'step3a_index':  ('The MISO index', 'IITM publishes two numbers every day, MISO1 and MISO2 (Suhas et al. 2013). Together they say <b>where in the cycle</b> we are '
                   '(the angle in the circle plot = phase 1-8) and <b>how strong</b> it is (distance from the centre; inside the circle = weak). '
                   'Red dot = 25 June 2006.'),
 'step3b_maps':   ('Learning the patterns', 'For 23 summers we ask, at every grid point: "when MISO1 is high, how much extra rain is there here? and when MISO2 is high?" '
                   '(a least-squares regression). The answer is two maps, A and B. They are fixed — learned once. '
                   'The right map shows where the index explains the filtered rain well (darker = better).'),
 'step4_recipe':  ('Building one day', 'For any day: take today\'s two index numbers and mix the two maps: <b>MISO rain = A × MISO1 + B × MISO2</b>. '
                   'Left + middle = right. This gives a clean map of only the MISO part of the rain for that day.'),
 'step4b_kept':   ('What we gained', 'Top: filtered rain still contains other things (e.g. the MJO, local storms that happen to last 25-90 days). '
                   'Bottom: the MISO rain keeps only what moves with the MISO index — the stripes are cleaner. Note: it is also <b>weaker</b>, '
                   'which matters in step 5.'),
 'step5_threshold': ('Where is the band?', 'A band is the area that is <b>unusually</b> wet. "Unusual" depends on the place: 3 mm/day extra is huge in one place and nothing in '
                   'another. So at each grid point we use σ (left): the typical size of 25-90-day swings there (Zhang & Ling 2017). '
                   'Cells with MISO rain ≥ +1σ are wet-band cells, ≤ -1σ dry-band cells (right). Only inside the MISO index region (dashed box).'),
 'step6_size':    ('Only big things', 'Touching cells are grouped into blobs (sides only, not corners). MISO bands are huge, so a blob must cover at least '
                   '<b>300,000 km²</b> (Kerns & Chen 2016, 2020) — smaller ones (grey) are dropped as noise.'),
 'step7_link':    ('Following it in time', 'A blob today is the same band as a blob yesterday if they <b>overlap by at least half</b> (Kerns & Chen). '
                   'Chains of linked blobs form one band; a band must last <b>at least 3 days</b> (Rajeevan et al. 2010). '
                   'Here the outlines every second day show the band walking north.'),
 'step8_result':  ('The result', 'Each tracked band becomes an object with dates, area, centre track and speed. Lines = the band centre latitude each day '
                   '(green wet, brown dry); the label is its northward speed from a straight-line fit. The main 2006 wet band (mid-June to early July) moves north at '
                   'about +1.2° per day — a typical MISO speed; a second wet band does the same in September. <b>Weak point:</b> in July-August 2006 the MISO was weak, the MISO rain stays below 1σ, '
                   'and no bands are found.'),
}
html = ['<!doctype html><html><head><meta charset="utf-8"><title>MISO step by step</title><meta name="viewport" content="width=device-width,initial-scale=1">',
        '<style>body{font-family:system-ui,sans-serif;max-width:1150px;margin:auto;padding:16px;line-height:1.5;background:#fff;color:#222}'
        'img{max-width:100%;border:1px solid #ddd}h2{margin-top:40px;border-top:2px solid #eee;padding-top:16px}.t{font-size:17px;background:#f6f8fa;padding:12px 16px;border-radius:6px}</style></head><body>',
        '<h1>How the MISO layer is made — step by step (real data, 2006)</h1>',
        '<p class="t"><b>The idea in one line:</b> take daily rain → keep only the slow 25-90-day wet/dry rhythm → keep only the part that follows the MISO index → '
        'mark where it is unusually wet or dry → keep big blobs → follow them from day to day.</p>']
for p in figs:
    k = os.path.basename(p)[:-4]; h, t = TXT[k]
    b64 = base64.b64encode(open(p, 'rb').read()).decode()
    html.append(f'<h2>{h}</h2><img src="data:image/png;base64,{b64}"><p class="t">{t}</p>')
html.append('</body></html>')
open(f'{OUT}/MISO_step_by_step.html', 'w').write('\n'.join(html)); print('saved', f'{OUT}/MISO_step_by_step.html')
