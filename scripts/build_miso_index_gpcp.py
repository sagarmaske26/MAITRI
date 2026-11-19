"""MISO index from GPCP 1DD v1.3 for 1997 -> latest available day, so the MISO layer also works after 2020, where the
official IITM index (data_whiplash/miso_index_official.csv) ends.

Recipe = the one that reproduced the official index best in our earlier check (draft/grl_paper/grl_v1_2026-10-19/
miso_strength_2026-10-19/miso_index_extend_1979.py and miso_index_replication_two_recipes.py; r ~0.90-0.93):
Suhas, Neena & Goswami (2013, Clim. Dyn., doi:10.1007/s00382-012-1462-5): daily anomalies (minus mean + 3 annual
harmonics), mean over 60.5-95.5E at latitudes 12.5S-30.5N, extended EOF with lagged copies 0..15 days, calibration JJAS
1997-2008, first two modes; one orthogonal rotation fitted to the official index on 1998-2008 (Procrustes,
Schonemann 1966) because the EEOF pair is near-degenerate. Phases from the official index's angle-phase mapping.
Validation: independent years 2009-2020 against the official index.
Output: data/miso_index_gpcp.csv (date, MISO1, MISO2, amplitude, MISO_Phase), data/miso_index_gpcp_report.txt
"""
import sys, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import miso

R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
REP = []
def say(*a):
    t = ' '.join(str(x) for x in a); print(t, flush=True); REP.append(t)

off = pd.read_csv('/scratch/deleted_monthly/sagar/data_whiplash/miso_index_official.csv', parse_dates=['date']).drop_duplicates('date').set_index('date')
ang = np.degrees(np.arctan2(off.MISO2, off.MISO1)) % 360; bins = np.arange(0, 361, 45)
tab = pd.crosstab(pd.cut(ang, bins), off.MISO_Phase); ph_of_bin = [int(tab.iloc[k].idxmax()) for k in range(8)]
def phase(m1, m2):
    a = np.degrees(np.arctan2(m2, m1)) % 360; return np.array(ph_of_bin)[np.clip(np.digitize(a, bins, right=True) - 1, 0, 7)]
def score(mi, t):
    o_ = off.reindex(t); ok = o_.MISO1.notna().values; o_ = o_[ok]; mi = mi[ok]; amp = np.hypot(mi[:, 0], mi[:, 1])
    ph = phase(mi[:, 0], mi[:, 1]); dd = np.abs(ph - o_.MISO_Phase.values); dd = np.minimum(dd, 8 - dd)
    return (f'r(MISO1) {np.corrcoef(mi[:, 0], o_.MISO1)[0, 1]:.3f}  r(MISO2) {np.corrcoef(mi[:, 1], o_.MISO2)[0, 1]:.3f}  '
            f'r(amp) {np.corrcoef(amp, o_.amplitude)[0, 1]:.3f} | same phase {np.mean(dd == 0) * 100:5.1f}%  within one '
            f'{np.mean(dd <= 1) * 100:5.1f}% (n={ok.sum()})')

pr = miso.read_gpcp_1dd('/scratch/deleted_monthly/sagar/raw_datasets/GPCP_1DD_v1.3', box=(60, 96, -12.6, 30.6))
x = pr.sel(lon=slice(60, 96)).mean('lon')
t = pd.DatetimeIndex(x.time.values).normalize(); X = x.values.astype(float); X = np.where(np.isfinite(X), X, np.nanmean(X, 0))
w = 2 * np.pi * t.dayofyear.values / 365.25
H = np.column_stack([np.ones_like(w)] + [g(k * w) for k in (1, 2, 3) for g in (np.cos, np.sin)])
A = X - H @ np.linalg.lstsq(H, X, rcond=None)[0]
jj = np.flatnonzero(t.month.isin([6, 7, 8, 9]) & (np.arange(len(t)) >= 15)); yr = t.year.values[jj]
ext = lambda idx: np.hstack([A[idx - k] for k in range(16)])
cal = jj[(yr >= 1997) & (yr <= 2008)]; Xc = ext(cal); mu = Xc.mean(0); _, s, Vt = np.linalg.svd(Xc - mu, full_matrices=False)
E = Vt[:2] / ((Xc - mu) @ Vt[:2].T).std(0)[:, None]; pc = lambda idx: (ext(idx) - mu) @ E.T
fi = jj[(yr >= 1998) & (yr <= 2008)]; o_f = off.reindex(t[fi])[['MISO1', 'MISO2']].values; m = np.isfinite(o_f).all(1)
Uq, _, Vq = np.linalg.svd(pc(fi)[m].T @ o_f[m]); Rot = Uq @ Vq
idx = lambda a, b: jj[(yr >= a) & (yr <= b)]
say(f'GPCP 1DD {t[0].date()}..{t[-1].date()}; EEOF1+2 {(s[:2] ** 2).sum() / (s ** 2).sum() * 100:.1f}% of variance (JJAS 1997-2008)')
for per, (a, b) in (('2009-2020 (independent)', (2009, 2020)), ('1998-2020 (all)', (1998, 2020))):
    say(f'  {per:24s} ' + score(pc(idx(a, b)) @ Rot, t[idx(a, b)]))
mi = pc(jj) @ Rot; amp = np.hypot(mi[:, 0], mi[:, 1])
pd.DataFrame({'date': t[jj], 'MISO1': mi[:, 0], 'MISO2': mi[:, 1], 'amplitude': amp,
              'MISO_Phase': phase(mi[:, 0], mi[:, 1])}).to_csv(f'{R}/data/miso_index_gpcp.csv', index=False)
open(f'{R}/data/miso_index_gpcp_report.txt', 'w').write('\n'.join(REP) + '\n'); say('saved data/miso_index_gpcp.csv (JJAS days)')
