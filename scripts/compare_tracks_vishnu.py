"""Steps 5-6 of the Vishnu et al. (2020) LPS reproduction: classify our TempestExtremes tracks and compare them with the
published ERA5 catalogue (Zenodo 3890646) for the same season.
Classification = Vishnu's Zenodo Python scripts (6-hourly thresholds):
  moist LPS  : RH850 (3 deg mean) >= 85 % on >= 4 track points (1 day, cumulative), else heat low   (Python_Moist_LPS_heat_low.py)
  depression : deltaslp >= 400 Pa AND max 10 m wind (3 deg) >= 8.5 m/s on >= 1 consecutive 6-h point, else low (Python_Low_Depression.py)
  South Asia : genesis point 5-30N, 50-100E (Python_Region.py); season: genesis month Jun-Sep (Python_Season.py)
Matching = Vishnu 2020 sec. 2.5: two tracks match when their points are within 3 deg great-circle distance for >= 1 day
(here: >= 4 common 6-hourly times). Catalogue (hourly) is sampled at 00/06/12/18 UTC.
CSI = matches / (matches + mean of the non-matches of the two sets).
usage: compare_tracks_vishnu.py YEAR"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from moaap_india import paths

Y = int(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OURS = f'{ROOT}/data/era5_vishnu_0p25/te_{Y}/LPS_track.txt'
T0, T1 = pd.Timestamp(Y, 6, 1), pd.Timestamp(Y, 9, 30, 18)


def read_gfdl(f, cols):
    """GFDL track file: 'start N y m d h' then N lines 'i j <cols...> y m d h'."""
    tracks, cur = [], None
    for line in open(f):
        p = line.split()
        if not p:
            continue
        if p[0] == 'start':
            cur = []; tracks.append(cur); continue
        v = [float(x) for x in p[2:-4]]
        cur.append(dict(zip(cols, v), time=pd.Timestamp(int(p[-4]), int(p[-3]), int(p[-2]), int(p[-1]))))
    return [pd.DataFrame(t) for t in tracks]


cols = ['lon', 'lat', 'psi', 'slp', 'deltaslp', 'wind', 'rh', 'zs', 'lsm', 'acepsl', 'ace', 'pdi', 'ike']
ours = read_gfdl(OURS, cols)
cat = [t for t in read_gfdl(paths.get('LPS_VISHNU_ERA5_CATALOGUE'), cols) if t.time.iloc[-1] >= T0 and t.time.iloc[0] <= T1]


def classify(t, step_per_day):
    moist = (t.rh >= 85).sum() >= step_per_day
    run = best = 0
    for d, w in zip(t.deltaslp, t.wind):
        run = run + 1 if (d >= 400 and w >= 8.5) else 0
        best = max(best, run)
    dep = best >= step_per_day // 4          # 6 h: 1 step (6-hourly), 6 steps (hourly)
    g = t.iloc[0]
    sa = 5 <= g.lat <= 30 and 50 <= g.lon <= 100
    return moist, dep, sa, g.time


def summarise(tracks, spd, tag):
    rows = []
    for k, t in enumerate(tracks):
        m, d, sa, g = classify(t, spd)
        rows.append(dict(set=tag, id=k, moist=m, depression=d, south_asia=sa, genesis=g, n=len(t),
                         life_h=(t.time.iloc[-1] - t.time.iloc[0]).total_seconds() / 3600, lat0=t.lat.iloc[0], lon0=t.lon.iloc[0]))
    return pd.DataFrame(rows)


S_o = summarise(ours, 4, 'ours')
S_c = summarise(cat, 24, 'vishnu')                # classification on the full hourly catalogue track, as published
cat6 = [t[(t.time.dt.hour % 6 == 0) & (t.time >= T0) & (t.time <= T1)].reset_index(drop=True) for t in cat]


def gcd(lat1, lon1, lat2, lon2):
    la1, lo1, la2, lo2 = map(np.radians, (lat1, lon1, lat2, lon2))
    c = np.sin(la1) * np.sin(la2) + np.cos(la1) * np.cos(la2) * np.cos(lo2 - lo1)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def matches(A, B):
    """pairs (a, b, n_common_close, mean_dist) with >= 4 common times within 3 deg."""
    out = []
    for a, ta in enumerate(A):
        ia = ta.set_index('time')
        for b, tb in enumerate(B):
            if len(tb) == 0 or tb.time.iloc[0] > ta.time.iloc[-1] or tb.time.iloc[-1] < ta.time.iloc[0]:
                continue
            j = ia.join(tb.set_index('time').add_suffix('_b'), how='inner')
            if len(j) < 4:
                continue
            d = gcd(j.lat, j.lon, j.lat_b, j.lon_b)
            if (d <= 3).sum() >= 4:
                out.append((a, b, int((d <= 3).sum()), float(d[d <= 3].mean())))
    return pd.DataFrame(out, columns=['ours', 'vishnu', 'n_close', 'mean_dist_deg'])


def report(label, so, sc):
    A = [ours[i] for i in so.id]; B = [cat6[i] for i in sc.id]
    M = matches(A, B)
    hit_o = M.ours.nunique(); hit_c = M.vishnu.nunique()
    non_o, non_c = len(A) - hit_o, len(B) - hit_c
    csi = hit_c / (hit_c + (non_o + non_c) / 2) if len(B) else np.nan
    print(f'\n== {label}: ours {len(A)} tracks, Vishnu {len(B)} tracks')
    print(f'   Vishnu tracks found by us (hit ratio): {hit_c}/{len(B)} = {100*hit_c/max(len(B),1):.1f} %')
    print(f'   our tracks not in Vishnu (false alarm ratio): {non_o}/{len(A)} = {100*non_o/max(len(A),1):.1f} %')
    print(f'   CSI = {csi:.3f}' + (f';  mean distance of matched points {M.mean_dist_deg.mean():.2f} deg' if len(M) else ''))
    RESULTS.append(dict(year=Y, set=label, n_ours=len(A), n_vishnu=len(B), hits=hit_c, hit_ratio=hit_c / max(len(B), 1),
                        false_alarms=non_o, far=non_o / max(len(A), 1), csi=csi,
                        mean_dist_deg=M.mean_dist_deg.mean() if len(M) else np.nan,
                        n_dep_ours=int((so.moist & so.depression).sum()), n_dep_vishnu=int((sc.moist & sc.depression).sum())))
    return M


RESULTS = []


print(f'{Y} JJAS. ours: {len(ours)} tracks (all, 35S-35N); Vishnu catalogue overlapping JJAS: {len(cat)}')
in_season = lambda s: s[(s.genesis >= T0) & (s.genesis <= T1)]
so_all, sc_all = in_season(S_o), in_season(S_c)
report('all tracks, genesis in JJAS, 35S-35N', so_all, sc_all)
nh = lambda s: s[s.lat0 > 0]
report('Northern Hemisphere, genesis in JJAS', nh(so_all), nh(sc_all))
sa_o, sa_c = so_all[so_all.south_asia], sc_all[sc_all.south_asia]
M = report('South Asia (genesis 5-30N 50-100E), all LPS incl. heat lows', sa_o, sa_c)
report('South Asia, moist LPS only', sa_o[sa_o.moist], sa_c[sa_c.moist])
for lab, s in (('ours', sa_o), ('Vishnu', sa_c)):
    print(f'   {lab:7s} South Asia: {len(s)} LPS, {s.moist.sum()} moist, {(s.moist & s.depression).sum()} moist depressions, '
          f'median life {s.life_h.median():.0f} h')
pd.concat([S_o, S_c]).to_csv(f'{ROOT}/data/lps_vishnu_repro_tracks_{Y}.csv', index=False)
print(f'\nsaved data/lps_vishnu_repro_tracks_{Y}.csv')
SUM = f'{ROOT}/data/lps_vishnu_repro_summary.csv'
old = pd.read_csv(SUM) if os.path.exists(SUM) else pd.DataFrame()
if len(old):
    old = old[old.year != Y]
pd.concat([old, pd.DataFrame(RESULTS)]).sort_values(['year', 'set']).to_csv(SUM, index=False)
print('updated', SUM)
