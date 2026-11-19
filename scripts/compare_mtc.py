"""Compare our MTC tracks (data/mtc_tracks_<Y>.csv) with the published numbers (docs/mtc_method_audit.md, section E).
E1 [K21 sec 4.1]  261 MTC tracks over South Asia (0-30N, 50-140E), JJAS 2000-2015 (manual tracking) = 16.3 per season.
E2 [K21 4.1.2]    Arabian Sea (0-30N, 50-75E) MTC genesis by month: Jun 42 %, Jul 20 %, Aug 13 %, Sep 23 %.
E4 [K23 sec 6]    191 rainy, long-lived, intense systems in D2, JJAS 1998-2019 = 8.7 per season;
                  Type 1 (genesis in D3) 51 %, Type 2 (in situ) 48 %.
K23 selection (sec 6, Fig 5, footnote 2): life > 3 d; intense xi_m > 2e-5; >= 24 h (4 six-hourly points) in D2;
rain >= 7.6 mm/day during the lifespan. Rain: GPCP 1DD daily 1 deg (stand-in for TRMM 3B42, which K23 used).
Readings tested (paper ambiguous, audit D4-D5):
  rain_D1text : mean rain over D1 = 68-72E 15-22N (K23 sec 3.1 text) on the track days
  rain_D1fig  : mean rain over D1 = 68-74E 18-22N (K23 Fig 5)
  rain_8x8    : mean rain in 8 x 8 deg around the centre (footnote 2)
  intensity   : lifetime maximum of xi_m > 2e-5 ('max') or lifetime mean ('mean')
usage: compare_mtc.py YEAR0-YEAR1"""
import sys, glob, numpy as np, pandas as pd, xarray as xr
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import miso
y0, y1 = map(int, sys.argv[1].split('-'))
D2 = (65, 74, 15, 25); D3 = (75, 90, 13, 30)
D1T = (68, 72, 15, 22); D1F = (68, 74, 18, 22)
inb = lambda la, lo, b: (lo >= b[0]) & (lo <= b[1]) & (la >= b[2]) & (la <= b[3])

files = {int(f.split('_')[-1][:4]): f for f in glob.glob(f'{R}/data/mtc_tracks_*.csv') if f.split('_')[-1][:4].isdigit()
         and len(f.split('_')[-1]) == 8}
years = [y for y in range(y0, y1 + 1) if y in files]
print('years with tracks:', years)
pr = miso.read_gpcp_1dd('/scratch/deleted_monthly/sagar/raw_datasets/GPCP_1DD_v1.3', box=(55, 100, 5, 35),
                        years=set(years))
box_mean = lambda b: pr.sel(lon=slice(b[0], b[1]), lat=slice(b[2], b[3])).mean(('lat', 'lon')).to_series()
r_d1t, r_d1f = box_mean(D1T), box_mean(D1F)

rows = []
for Y in years:
    tr = pd.read_csv(files[Y], parse_dates=['time'])
    tr = tr[(tr.time >= f'{Y}-06-01') & (tr.time <= f'{Y}-09-30T18')]
    for tid, g in tr.groupby('track_id'):
        g = g.sort_values('time')
        days = g.time.dt.normalize().unique()
        r8 = []
        for d in days:
            p = g[g.time.dt.normalize() == d].iloc[0]
            try:
                r8.append(float(pr.sel(time=d, lat=slice(p.lat - 4, p.lat + 4), lon=slice(p.lon - 4, p.lon + 4)).mean()))
            except KeyError:
                pass
        rows.append(dict(year=Y, track_id=tid, t0=g.time.iloc[0], lat0=g.lat.iloc[0], lon0=g.lon.iloc[0],
                         life_d=g.lifetime_h.iloc[0] / 24, is_mtc=bool(g.is_mtc.iloc[0]),
                         xi_max=g.xi_m.max(), xi_mean=g.xi_m.mean(),
                         n_in_D2=int(inb(g.lat, g.lon, D2).sum()), gen_D3=bool(inb(g.lat.iloc[0], g.lon.iloc[0], D3)),
                         gen_AS=bool(inb(g.lat.iloc[0], g.lon.iloc[0], (50, 75, 0, 30))),
                         rain_D1text=float(r_d1t.reindex(days).mean()), rain_D1fig=float(r_d1f.reindex(days).mean()),
                         rain_8x8=float(np.nanmean(r8)) if r8 else np.nan))
T = pd.DataFrame(rows)
T.to_csv(f'{R}/data/mtc_compare_{y0}_{y1}.csv', index=False)
ny = len(years)
print(f'\n=== E1 [K21]: MTC tracks per season, South Asia 0-30N 50-140E (K21: 261 in 2000-2015 = 16.3/season, manual)')
k21 = T[T.is_mtc & T.year.between(2000, 2015)]
n21 = len(set(T[T.year.between(2000, 2015)].year))
print(f'ours: {len(k21)} MTC tracks in {n21} seasons = {len(k21) / max(n21, 1):.1f}/season; all tracks > 3 d: '
      f'{len(T[T.year.between(2000, 2015)]) / max(n21, 1):.1f}/season')
print('\n=== E2 [K21]: Arabian Sea MTC genesis by month (K21: Jun 42, Jul 20, Aug 13, Sep 23 %)')
a = T[T.is_mtc & T.gen_AS]
print((a.t0.dt.month.value_counts(normalize=True).sort_index() * 100).round(0).rename({6: 'Jun', 7: 'Jul', 8: 'Aug', 9: 'Sep'}).to_dict(),
      f'(n = {len(a)})')
print(f'\n=== E4 [K23]: selected systems per season, 1998-2019 (K23: 191 = 8.7/season; Type 1 51 %)')
for inten in ('max', 'mean'):
    for rain in ('rain_D1text', 'rain_D1fig', 'rain_8x8'):
        s = T[(T.life_d > 3) & (T[f'xi_{inten}'] > 2e-5) & (T.n_in_D2 >= 4) & (T[rain] >= 7.6)]
        print(f'  intensity {inten:4s} | rain {rain:11s}: {len(s):4d} = {len(s) / ny:4.1f}/season | Type 1 (genesis D3) '
              f'{100 * s.gen_D3.mean() if len(s) else np.nan:3.0f} %')
