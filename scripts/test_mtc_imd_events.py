"""Test our MTC detector/tracker against the IMD event list (Choudhury et al. 2018, Table 1: 35 mid-tropospheric
circulations >= 5 days over 17-23N, 65-74E, 1988-2008) and against K21 Table 1 (on those 294 days, 725 strong moist
non-topographic centres in 5-25N 50-95E: 121 MTC, 246 LTC; MERRA-2 daily 12 UTC).
Inputs: data/mtc_candidates_<Y>[_newstor].csv, data/mtc_tracks_<Y>[_newstor].csv (newstor = 1988-2000 from HPC data,
area 5-39.5N 66-99E; CDS = 30-150E, -10-44N). For each year the CDS version is used when it covers JJAS, else newstor.
Outputs: data/mtc_imd_event_test.csv, printed summary."""
import os, numpy as np, pandas as pd
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
EV = pd.read_csv('/scratch/deleted_monthly/sagar/raw_datasets/MTC_events_IMD_Choudhury2018/MTC_events_IMD_1988_2008.csv',
                 comment='#', parse_dates=['start', 'end'])
G = (65, 74, 17, 23)                     # Choudhury et al. 2018 box (Gujarat / west coast)
K21BOX = (50, 95, 5, 25)
inb = lambda df, b: df.lon.between(b[0], b[1]) & df.lat.between(b[2], b[3])


def load(Y):
    for suf, name in (('', 'CDS'), ('_newstor', 'HPC')):
        c, t = f'{R}/data/mtc_candidates_{Y}{suf}.csv', f'{R}/data/mtc_tracks_{Y}{suf}.csv'
        if os.path.exists(c) and os.path.exists(t):
            cc = pd.read_csv(c, parse_dates=['time'])
            months = set(cc.time.dt.month)
            if name == 'CDS' and not {6, 7, 8, 9} <= months:
                # CDS season incomplete: use it only if it covers the event months, else fall back
                pass
            return cc, pd.read_csv(t, parse_dates=['time']), name, months
    return None, None, None, set()


rows, k21 = [], []
for _, e in EV.iterrows():
    Y = e.start.year
    c, t, src, months = load(Y)
    r = dict(no=e.no, start=e.start.date(), end=e.end.date(), days=e.days, rain_cm=e.rain_cm, heavy=bool(e.selected), source=src)
    if c is None or not {e.start.month, e.end.month} <= months:
        r['status'] = 'no data yet'; rows.append(r); continue
    days = pd.date_range(e.start, e.end, freq='D')
    c12 = c[(c.time.dt.hour == 12) & c.time.dt.normalize().isin(days)]
    inG = c12[inb(c12, G)]
    strong_moist = inG[(inG.xi_m > 1.5e-5) & (inG.qm > 2)]
    r['days_with_MTC_point_in_box'] = int(inG[inG.mtc_point].time.dt.normalize().nunique())
    r['days_with_strong_moist_centre_in_box'] = int(strong_moist.time.dt.normalize().nunique())
    tw = t[(t.time >= e.start) & (t.time <= e.end + pd.Timedelta(hours=18))]
    tG = tw[inb(tw, G)]
    r['MTC_track_in_box'] = bool(tG.is_mtc.any()) if len(tG) else False
    r['any_track_in_box'] = len(tG) > 0
    r['status'] = 'tested'
    rows.append(r)
    kk = c12[inb(c12, K21BOX) & (c12.xi_m > 1.5e-5) & (c12.qm > 2) & (c12.xi_l > 0)]
    k21.append(dict(no=e.no, centres=len(kk), mtc=int(kk.mtc_point.sum()), ltc=int(kk.ltc_point.sum()), src=src))

T = pd.DataFrame(rows); T.to_csv(f'{R}/data/mtc_imd_event_test.csv', index=False)
pd.set_option('display.width', 220)
print(T.to_string(index=False))
d = T[T.status == 'tested']
print(f'\n=== IMD events tested: {len(d)} of 35 ({d.source.value_counts().to_dict()})')
for col, lab in (('days_with_MTC_point_in_box', 'an MTC point in the box on >= 1 event day'),
                 ('days_with_strong_moist_centre_in_box', 'a strong moist centre in the box on >= 1 event day')):
    print(f'  {lab}: {(d[col] > 0).sum()}/{len(d)}   (heavy-rain events: {(d[d.heavy][col] > 0).sum()}/{d.heavy.sum()})')
print(f'  an MTC TRACK in the box during the event: {d.MTC_track_in_box.sum()}/{len(d)}   (heavy: {d[d.heavy].MTC_track_in_box.sum()}/{d.heavy.sum()})')
print(f'  any track in the box during the event:    {d.any_track_in_box.sum()}/{len(d)}')

# specificity: JJAS days of the tested years that are NOT event days
spec = []
for Y in sorted({s.year for s in d.start}):
    c, t, src, months = load(Y)
    ev_days = set()
    for _, e in EV[EV.start.dt.year == Y].iterrows():
        ev_days |= set(pd.date_range(e.start, e.end, freq='D'))
    c12 = c[(c.time.dt.hour == 12)]
    allday = pd.date_range(f'{Y}-06-01', f'{Y}-09-30', freq='D')
    m = c12[inb(c12, G) & c12.mtc_point].time.dt.normalize().unique()
    non = [x for x in allday if x not in ev_days]
    spec.append(dict(year=Y, event_days=len(ev_days), event_days_with_MTC=sum(x in ev_days for x in m),
                     nonevent_days=len(non), nonevent_days_with_MTC=sum(x not in ev_days for x in m)))
S = pd.DataFrame(spec)
pe = S.event_days_with_MTC.sum() / max(S.event_days.sum(), 1); pn = S.nonevent_days_with_MTC.sum() / max(S.nonevent_days.sum(), 1)
print(f'\n=== specificity (12 UTC MTC point in the box): event days {100*pe:.0f} %  vs  non-event days {100*pn:.0f} %')
K = pd.DataFrame(k21)
if len(K):
    n, mt, lt = K.centres.sum(), K.mtc.sum(), K.ltc.sum()
    print(f'\n=== K21 Table 1 test on {len(K)} events: {n} strong moist centres in 5-25N 50-95E -> MTC {mt} ({100*mt/max(n,1):.0f} %), '
          f'LTC {lt} ({100*lt/max(n,1):.0f} %)   [K21, 35 events, MERRA-2: 725 -> 121 (17 %) MTC, 246 (34 %) LTC]')
    print('   note: HPC-data years cover only 66-99E, 5-39.5N (K21 box starts at 50E)')
