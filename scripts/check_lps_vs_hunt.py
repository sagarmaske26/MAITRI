"""Compare our Hurley & Boos LPS tracks with the Hunt et al. (2021) catalogue for one season (years <= 2019).
Counts tracks with genesis in the Indian domain (60-100E, 5-30N; JJAS) and matches tracks that stay within 3 deg of
each other for >= 1 day (the matching rule of Vishnu et al. 2020). usage: check_lps_vs_hunt.py YEAR"""
import sys, numpy as np, pandas as pd
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; sys.path.insert(0, R)
from moaap_india import lps
Y = sys.argv[1]
d = pd.read_csv(f'{R}/data/lps_hb_tracks_{Y}.csv', parse_dates=['time'])
g = d.groupby('track_id').first()
ours = g[g.lon.between(60, 100) & g.lat.between(5, 30) & (g.time >= f'{Y}-06-01')].index
h = lps.read_hunt('/scratch/deleted_monthly/sagar/raw_datasets/LPS_tracks_Hunt2021/lps-tracks_v2.1.2_1979-2019.csv')
h = h[(h.time >= f'{Y}-06-01') & (h.time <= f'{Y}-09-30T18')]
hg = h.groupby('track_id').first()
hunt = hg[hg.lon.between(60, 100) & hg.lat.between(5, 30)].index
m = h[h.track_id.isin(hunt)].merge(d[d.track_id.isin(ours)], on='time', suffixes=('_h', '_o'))
m['dist'] = np.hypot(m.lat_h - m.lat_o, (m.lon_h - m.lon_o) * np.cos(np.deg2rad(m.lat_h)))
pairs = m[m.dist <= 3].groupby(['track_id_h', 'track_id_o']).size()
pairs = pairs[pairs >= 4]
mh = {i for i, _ in pairs.index}; mo = {j for _, j in pairs.index}
cat = d.groupby('track_id').track_category.first().loc[ours].value_counts().to_dict()
print(f'{Y} JJAS, genesis 60-100E 5-30N: ours {len(ours)} {cat} | Hunt {len(hunt)} | Hunt matched {len(mh)}/{len(hunt)} '
      f'| ours matched {len(mo)}/{len(ours)}  (HB15: ~16 per summer over India, 12 lows + 4 depressions)')
