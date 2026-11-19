"""Compare LPS tracker variants (data/lps_compare/lps_hb_<variant>_<Y>.csv) with reference catalogues.
References: Vishnu et al. 2020 ERA5 (all LPS, flag moist = RH850 >= 85 % on >= 24 hourly points, authors' rule);
            Hurley & Boos 2015 ERA-Interim tracks when available (reader to be added once the file format is known).
Counting  : systems whose GENESIS (first point) lies in 60-100E, 5-30N, JJAS [HB15 count by genesis].
Matching  : same 6-h time, centres within 3 deg for >= 4 shared 6-h points (= 1 day) [Vishnu et al. 2020 sec 2.5].
usage     : compare_lps_variants.py VARIANT [VARIANT ...] --years 2001-2011"""
import sys, numpy as np, pandas as pd
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
args = sys.argv[1:]
i = args.index('--years'); y0, y1 = map(int, args[i + 1].split('-')); variants = args[:i]
YEARS = list(range(y0, y1 + 1))

# --- Vishnu ERA5, all tracks with moist flag (6-hourly subsample)
rows, tid, buf = [], -1, []
def flush(b, t):
    if not b:
        return
    moist = sum(r[4] >= 85 for r in b) >= 24
    for r in b:
        if r[5] % 6 == 0 and 40 <= r[0] <= 120 and -10 <= r[1] <= 40 and y0 <= r[2] <= y1:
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


def genesis_box(df):
    g = df.groupby('track_id').first()
    return list(g[g.lon.between(60, 100) & g.lat.between(5, 30)].index)


def match(a, a_ids, b, b_ids):
    """returns (matched ids of a, matched ids of b)"""
    m = a[a.track_id.isin(a_ids)].merge(b[b.track_id.isin(b_ids)], on='time', suffixes=('_a', '_b'))
    if m.empty:
        return set(), set()
    m['dist'] = np.hypot(m.lat_a - m.lat_b, (m.lon_a - m.lon_b) * np.cos(np.deg2rad(m.lat_a)))
    p = m[m.dist <= 3].groupby(['track_id_a', 'track_id_b']).size()
    p = p[p >= 4]
    return {i for i, _ in p.index}, {j for _, j in p.index}


out = []
for var in variants:
    for Y in YEARS:
        try:
            d = pd.read_csv(f'{R}/data/lps_compare/lps_hb_{var}_{Y}.csv', parse_dates=['time'])
        except FileNotFoundError:
            continue
        d = season(d, Y)
        ours = genesis_box(d)
        g = d.groupby('track_id').agg(cat=('track_category', 'first'), t0=('time', 'min'), t1=('time', 'max'),
                                      vmax=('vort850', 'max'))
        v = season(V, Y); vall = genesis_box(v)
        vflag = v.groupby('track_id').moist.first()
        vm = [i for i in vall if vflag[i]]
        mo_all, mv_all = match(d, ours, v, vall)
        mo_m, mv_m = match(d, ours, v, vm)
        cats = g.loc[ours, 'cat'].value_counts()
        life = ((g.loc[ours, 't1'] - g.loc[ours, 't0']) / pd.Timedelta(days=1)).median()
        out.append(dict(variant=var, year=Y, ours=len(ours), low=cats.get('low', 0), dep=cats.get('depression', 0),
                        deep=cats.get('deep depression', 0), life_med_d=round(life, 1),
                        vishnu_all=len(vall), vishnu_moist=len(vm),
                        hit_moist=len(mv_m), hit_all=len(mv_all), ours_matched=len(mo_all),
                        false_alarm=len(ours) - len(mo_all)))
T = pd.DataFrame(out)
pd.set_option('display.width', 200)
print(T.to_string(index=False))
S = T.groupby('variant')[['ours', 'low', 'dep', 'deep', 'vishnu_all', 'vishnu_moist', 'hit_moist', 'hit_all',
                          'ours_matched', 'false_alarm']].sum()
S['hit_ratio_moist'] = (S.hit_moist / S.vishnu_moist).round(2)
S['hit_ratio_all'] = (S.hit_all / S.vishnu_all).round(2)
S['false_alarm_ratio'] = (S.false_alarm / S.ours).round(2)
S['per_summer'] = (S.ours / T.groupby('variant').year.count()).round(1)
print('\nTOTALS', f'{y0}-{y1}'); print(S.to_string())
T.to_csv(f'{R}/data/lps_compare/compare_vs_vishnu_{y0}_{y1}.csv', index=False)
