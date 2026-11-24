"""Export our Vishnu et al. (2020) LPS tracks (TempestExtremes output, data/era5_vishnu_0p25/te_YEAR/LPS_track.txt) as a CSV
for plotting / MOAAP use: one row per 6-hourly track point.
Kept: moist LPS only (RH850 >= 85 % on >= 1 day cumulative; heat lows removed, Vishnu's Python_Moist_LPS_heat_low.py),
Northern Hemisphere genesis (SH psi minima are anticyclones, see methodology/LPS.md V1).
Columns: track_id, time, lat, lon, psi, slp, deltaslp, wind, rh, depression (track reaches depression strength:
deltaslp >= 400 Pa and 10 m wind >= 8.5 m/s for >= 6 h), is_depression_now (criteria met at this point), south_asia_genesis.
usage: export_vishnu_tracks.py YEAR  ->  data/lps_vishnu_tracks_YEAR.csv"""
import sys, os, pandas as pd
Y = int(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cols = ['lon', 'lat', 'psi', 'slp', 'deltaslp', 'wind', 'rh', 'zs', 'lsm', 'acepsl', 'ace', 'pdi', 'ike']
rows, tid = [], -1
for line in open(f'{ROOT}/data/era5_vishnu_0p25/te_{Y}/LPS_track.txt'):
    p = line.split()
    if not p:
        continue
    if p[0] == 'start':
        tid += 1; continue
    r = dict(zip(cols, map(float, p[2:-4])))
    r.update(track_id=tid, time=pd.Timestamp(int(p[-4]), int(p[-3]), int(p[-2]), int(p[-1])))
    rows.append(r)
d = pd.DataFrame(rows)
d['is_depression_now'] = (d.deltaslp >= 400) & (d.wind >= 8.5)
g = d.groupby('track_id')
moist = g.rh.apply(lambda s: (s >= 85).sum() >= 4)
dep = g.is_depression_now.apply(lambda s: s.any())              # 6-hourly: >= 1 consecutive point = 6 h
first = g.first()
nh = first.lat > 0
sa = (first.lat.between(5, 30)) & (first.lon.between(50, 100))
keep = moist & nh
d = d[d.track_id.isin(keep[keep].index)].copy()
d['depression'] = d.track_id.map(dep)
d['south_asia_genesis'] = d.track_id.map(sa)
out = f'{ROOT}/data/lps_vishnu_tracks_{Y}.csv'
d[['track_id', 'time', 'lat', 'lon', 'psi', 'slp', 'deltaslp', 'wind', 'rh', 'depression', 'is_depression_now', 'south_asia_genesis']].to_csv(out, index=False)
print(f'{Y}: {d.track_id.nunique()} moist NH LPS ({d[d.south_asia_genesis].track_id.nunique()} South Asia genesis, '
      f'{d[d.south_asia_genesis & d.depression].track_id.nunique()} of them depressions) -> {out}')
