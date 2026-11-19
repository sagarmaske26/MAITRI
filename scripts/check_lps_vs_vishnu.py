"""Compare our Hurley & Boos LPS tracks with the Vishnu et al. (2020) ERA5 LPS catalogue (TempestExtremes, hourly,
1979-2019; raw_datasets/LPS_tracks_Vishnu2020/LPS_Global_ERA5.dat). Moist-LPS filter exactly as the authors' script
Python_Moist_LPS_heat_low.py: RH850 (column 9) >= 85 % on >= 24 hourly points (ERA5 setting), otherwise heat low.
Their catalogue is sub-sampled to 6-hourly. Same counting and matching as check_lps_vs_hunt.py.
The first call caches the South-Asia part as data/vishnu_era5_moist_lps.csv.  usage: check_lps_vs_vishnu.py YEAR [YEAR ...]"""
import sys, os, numpy as np, pandas as pd
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
cache = f'{R}/data/vishnu_era5_moist_lps.csv'
if not os.path.exists(cache):
    rows, tid, buf = [], -1, []
    def flush(b, t):
        if b and sum(r[4] >= 85 for r in b) >= 24:
            for r in b:
                if r[5] % 6 == 0 and 40 <= r[0] <= 120 and -10 <= r[1] <= 40:
                    rows.append((t, pd.Timestamp(r[2], r[3], r[6], r[5]), r[0], r[1]))
    with open('/scratch/deleted_monthly/sagar/raw_datasets/LPS_tracks_Vishnu2020/LPS_Global_ERA5.dat') as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == 'start':
                flush(buf, tid); tid += 1; buf = []
                continue
            # lon, lat, year, month, RH, hour, day
            buf.append((float(p[2]), float(p[3]), int(p[15]), int(p[16]), float(p[8]), int(p[18]), int(p[17])))
    flush(buf, tid)
    pd.DataFrame(rows, columns=['track_id', 'time', 'lon', 'lat']).to_csv(cache, index=False)
V = pd.read_csv(cache, parse_dates=['time'])
for Y in sys.argv[1:]:
    d = pd.read_csv(f'{R}/data/lps_hb_tracks_{Y}.csv', parse_dates=['time'])
    g = d.groupby('track_id').first()
    ours = g[g.lon.between(60, 100) & g.lat.between(5, 30) & (g.time >= f'{Y}-06-01')].index
    v = V[(V.time >= f'{Y}-06-01') & (V.time <= f'{Y}-09-30T18')]
    vg = v.groupby('track_id').first()
    vis = vg[vg.lon.between(60, 100) & vg.lat.between(5, 30)].index
    m = v[v.track_id.isin(vis)].merge(d[d.track_id.isin(ours)], on='time', suffixes=('_v', '_o'))
    m['dist'] = np.hypot(m.lat_v - m.lat_o, (m.lon_v - m.lon_o) * np.cos(np.deg2rad(m.lat_v)))
    pairs = m[m.dist <= 3].groupby(['track_id_v', 'track_id_o']).size()
    pairs = pairs[pairs >= 4]
    mv = {i for i, _ in pairs.index}; mo = {j for _, j in pairs.index}
    print(f'{Y}: ours {len(ours)} | Vishnu ERA5 moist LPS {len(vis)} | Vishnu matched {len(mv)}/{len(vis)} | ours matched {len(mo)}/{len(ours)}')
