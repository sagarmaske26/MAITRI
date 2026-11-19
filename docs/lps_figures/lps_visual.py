"""Teaching figures: why our HB15 LPS tracker finds ~2x Vishnu's moist LPS."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf

R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
OUT = '/tmp/claude-2168/-scratch-deleted-monthly-sagar/d4934997-0894-4d36-9f1c-766ebd9f43da/scratchpad'
YEARS = [1980, 1981, 2006, 2008, 2009, 2014, 2015]

# --- Vishnu ERA5 catalogue, ALL tracks, with moist / heat-low flag (authors' rule: RH850>=85 % on >=24 hourly points)
rows, tid, buf = [], -1, []
def flush(b, t):
    if not b:
        return
    moist = sum(r[4] >= 85 for r in b) >= 24
    for r in b:
        if r[5] % 6 == 0 and 40 <= r[0] <= 120 and -10 <= r[1] <= 40 and r[2] in YEARS:
            rows.append((t, pd.Timestamp(r[2], r[3], r[6], r[5]), r[0], r[1], moist))
with open('/scratch/deleted_monthly/sagar/raw_datasets/LPS_tracks_Vishnu2020/LPS_Global_ERA5.dat') as f:
    for line in f:
        p = line.split()
        if not p:
            continue
        if p[0] == 'start':
            flush(buf, tid); tid += 1; buf = []; continue
        buf.append((float(p[2]), float(p[3]), int(p[15]), int(p[16]), float(p[8]), int(p[18]), int(p[17])))
flush(buf, tid)
V = pd.DataFrame(rows, columns=['track_id', 'time', 'lon', 'lat', 'moist'])

def season(df, Y):
    return df[(df.time >= f'{Y}-06-01') & (df.time <= f'{Y}-09-30T18')]

def genesis_in_box(df, idcol='track_id'):
    g = df.groupby(idcol).first()
    return g[g.lon.between(60, 100) & g.lat.between(5, 30)].index

def match(ours_df, ours_ids, vis_df, vis_ids):
    m = vis_df[vis_df.track_id.isin(vis_ids)].merge(ours_df[ours_df.track_id.isin(ours_ids)], on='time', suffixes=('_v', '_o'))
    m['dist'] = np.hypot(m.lat_v - m.lat_o, (m.lon_v - m.lon_o) * np.cos(np.deg2rad(m.lat_v)))
    p = m[m.dist <= 3].groupby(['track_id_v', 'track_id_o']).size()
    p = p[p >= 4]
    return {i for i, _ in p.index}, {j for _, j in p.index}

counts = []
store = {}
for Y in YEARS:
    d = pd.read_csv(f'{R}/data/lps_hb_tracks_{Y}.csv', parse_dates=['time'])
    d = d[d.time >= f'{Y}-06-01']
    ours = genesis_in_box(d)
    v = season(V, Y)
    vall = genesis_in_box(v)
    vflag = v.groupby('track_id').moist.first()
    vm = [i for i in vall if vflag[i]]; vd = [i for i in vall if not vflag[i]]
    mv_m, mo_m = match(d, ours, v, vm)      # ours matching a moist Vishnu LPS
    mv_d, mo_d = match(d, ours, v, vd)      # ours matching a dry Vishnu heat low
    counts.append(dict(year=Y, ours=len(ours), ours_moist=len(mo_m), ours_dry=len(mo_d - mo_m),
                       ours_none=len(set(ours) - mo_m - mo_d), v_moist=len(vm), v_dry=len(vd)))
    store[Y] = (d, ours, v, vm, vd, mo_m, mo_d)
C = pd.DataFrame(counts); print(C.to_string(index=False)); C.to_csv(f'{OUT}/lps_visual_counts.csv', index=False)

# ---------- Figure 1: the 2006 picture, three maps
Y = 2006
d, ours, v, vm, vd, mo_m, mo_d = store[Y]
ext = [55, 105, 0, 35]
fig, axs = plt.subplots(1, 3, figsize=(17, 6), subplot_kw=dict(projection=ccrs.PlateCarree()))
def base(ax, title):
    ax.set_extent(ext); ax.add_feature(cf.LAND, fc='0.93'); ax.coastlines(lw=0.6)
    ax.add_feature(cf.BORDERS, lw=0.3, ec='0.5')
    ax.plot([60, 100, 100, 60, 60], [5, 5, 30, 30, 5], 'k:', lw=0.8)
    ax.set_title(title, fontsize=11, loc='left')
def draw(ax, df, ids, col, lw=1.4, ls='-'):
    for i in ids:
        t = df[df.track_id == i]
        ax.plot(t.lon, t.lat, color=col, lw=lw, ls=ls, transform=ccrs.PlateCarree())
        ax.plot(t.lon.iloc[0], t.lat.iloc[0], 'o', color=col, ms=4, transform=ccrs.PlateCarree())

base(axs[0], f'(a) Vishnu et al. ERA5 catalogue, JJAS {Y}\nblue = moist LPS ({len(vm)})   red = dry heat low ({len(vd)})')
draw(axs[0], v, vd, 'tab:red'); draw(axs[0], v, vm, 'tab:blue', lw=1.8)

base(axs[1], f'(b) Our Hurley & Boos tracker, JJAS {Y}\nall {len(ours)} systems (black)')
draw(axs[1], d, ours, 'k', lw=1.0)

none = set(ours) - mo_m - mo_d; dry = mo_d - mo_m
base(axs[2], f'(c) Ours, sorted by what Vishnu calls them\nblue = moist ({len(mo_m)})  red = heat low ({len(dry)})  grey = not in Vishnu ({len(none)})')
draw(axs[2], d, none, '0.6', lw=1.0); draw(axs[2], d, dry, 'tab:red'); draw(axs[2], d, mo_m, 'tab:blue', lw=1.8)
for ax in axs:
    gl = ax.gridlines(draw_labels=True, lw=0.2, color='0.7'); gl.top_labels = gl.right_labels = False
fig.text(0.5, 0.02, 'Dots = where each system starts. Dotted box = 60-100E, 5-30N, the region used for counting.',
         ha='center', fontsize=10)
fig.savefig(f'{OUT}/lps_visual_1_maps_2006.png', dpi=130, bbox_inches='tight')

# ---------- Figure 2: counts per year, stacked
fig, ax = plt.subplots(1, 1, figsize=(11, 5))
x = np.arange(len(YEARS)); w = 0.38
ax.bar(x - w/2, C.v_moist, w, color='tab:blue', label='Vishnu: moist LPS')
ax.bar(x - w/2, C.v_dry, w, bottom=C.v_moist, color='tab:red', label='Vishnu: dry heat low')
ax.bar(x + w/2, C.ours_moist, w, color='tab:blue', ec='k', hatch='//')
ax.bar(x + w/2, C.ours_dry, w, bottom=C.ours_moist, color='tab:red', ec='k', hatch='//')
ax.bar(x + w/2, C.ours_none, w, bottom=C.ours_moist + C.ours_dry, color='0.75', ec='k', hatch='//',
       label='Ours (hatched): blue/red = matches Vishnu moist/dry, grey = no match')
ax.axhline(16, color='k', ls='--', lw=1); ax.text(len(YEARS) - 0.5, 16.5, 'HB15 paper: ~16 per summer "over India"', ha='right')
ax.set_xticks(x); ax.set_xticklabels(YEARS); ax.set_ylabel('systems starting in 60-100E, 5-30N (JJAS)')
ax.set_title('Left bar = Vishnu catalogue, right bar = our tracker', loc='left')
ax.legend(loc='upper left', fontsize=9, frameon=False); ax.spines[['top', 'right']].set_visible(False)
fig.savefig(f'{OUT}/lps_visual_2_counts.png', dpi=130, bbox_inches='tight')
print('done')

# ---------- Figure 3: what are the grey (unmatched) systems like?  pooled over all years
rec = []
for Y in YEARS:
    d, ours, v, vm, vd, mo_m, mo_d = store[Y]
    for i in ours:
        t = d[d.track_id == i]
        life = (t.time.iloc[-1] - t.time.iloc[0]) / pd.Timedelta(days=1)
        rec.append(dict(year=Y, grp='matched' if i in mo_m | mo_d else 'unmatched', life=life,
                        slp=t.slp_anom_hPa.max(), vort=t.vort850.max() * 1e5, cat=t.track_category.iloc[0],
                        lat0=t.lat.iloc[0], lon0=t.lon.iloc[0]))
Rr = pd.DataFrame(rec); Rr.to_csv(f'{OUT}/lps_visual_tracks.csv', index=False)
print(Rr.groupby('grp')[['life', 'slp', 'vort']].median())
print(pd.crosstab(Rr.grp, Rr.cat))
fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
for ax, col, lab, bins in [(axs[0], 'life', 'how long it lives (days)', np.arange(2, 16, 1)),
                           (axs[1], 'slp', 'deepest pressure drop (hPa)', np.arange(0, 14, 1)),
                           (axs[2], 'vort', 'strongest spin, 850 hPa vorticity (1e-5 /s)', np.arange(0, 62, 4))]:
    for g, c in [('matched', 'tab:blue'), ('unmatched', '0.5')]:
        x = Rr[Rr.grp == g][col].clip(upper=bins[-1] - 0.01)
        ax.hist(x, bins=bins, color=c, alpha=0.6, label=f'{g} (median {x.median():.1f})')
    ax.set_xlabel(lab); ax.legend(frameon=False, fontsize=9); ax.spines[['top', 'right']].set_visible(False)
axs[0].set_ylabel('number of our systems (7 summers)')
fig.suptitle('Our systems: blue = Vishnu also has it, grey = only we have it', x=0.02, ha='left')
fig.savefig(f'{OUT}/lps_visual_3_grey_vs_blue.png', dpi=130, bbox_inches='tight')
