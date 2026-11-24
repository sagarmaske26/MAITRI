"""Check our 850 hPa streamfunction against the Vishnu et al. (2020) ERA5 catalogue (Zenodo 3890646).
The catalogue stores, at every track point, the grid indices (i, j) on the ERA5 0.25 grid (lon = 0.25 i, lat = 90 - 0.25 j)
and the streamfunction minimum at that point (column 5). If our psi equals theirs, the method is reproduced.
usage: compare_psi_vishnu.py YEAR [psi_file ...]   (default: data/era5_vishnu_0p25/psi850_6h_YEAR.nc and ..._nomask.nc if present)
Only catalogue times at 00/06/12/18 UTC in Jun-Sep are used (our psi is 6-hourly)."""
import sys, os, numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from moaap_india import paths

Y = int(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
files = sys.argv[2:] or [f for f in (f'{ROOT}/data/era5_vishnu_0p25/psi850_6h_{Y}.nc', f'{ROOT}/data/era5_vishnu_0p25/psi850_6h_{Y}_nomask.nc') if os.path.exists(f)]
CAT = paths.get('LPS_VISHNU_ERA5_CATALOGUE')

rows, tid = [], -1
for line in open(CAT):
    p = line.split()
    if p[0] == 'start':
        tid += 1; keep = int(p[2]) in (Y, Y - 1)        # tracks starting in Y (or late Y-1)
        continue
    if keep:
        yy, mm, dd, hh = map(int, p[15:19])
        if yy == Y and 6 <= mm <= 9 and hh % 6 == 0:
            rows.append((tid, int(p[0]), int(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[8]), pd.Timestamp(yy, mm, dd, hh)))
cat = pd.DataFrame(rows, columns=['track', 'i', 'j', 'lon', 'lat', 'psi_vishnu', 'rh', 'time'])
assert np.allclose(cat.lon, 0.25 * cat.i) and np.allclose(cat.lat, 90 - 0.25 * cat.j), 'grid index convention differs'
print(f'catalogue points {Y} JJAS 6-hourly: {len(cat)} on {cat.track.nunique()} tracks')

sa = (cat.lat >= 5) & (cat.lat <= 30) & (cat.lon >= 60) & (cat.lon <= 100)
out = []
for f in files:
    psi = xr.open_dataset(f)['psi']
    t_index = pd.Index(pd.to_datetime(psi.time.values))
    it = t_index.get_indexer(cat.time)
    ok = it >= 0
    c = cat[ok].copy()
    P = psi.values if psi.size < 2e9 else None
    vals, ismin = [], []
    for k, r in c.iterrows():
        fld = psi.isel(time=t_index.get_loc(r.time)).values if P is None else P[t_index.get_loc(r.time)]
        vals.append(fld[r.j, r.i])
        box = fld[max(r.j - 1, 0):r.j + 2, [(r.i + d) % 1440 for d in (-1, 0, 1)]]
        ismin.append(fld[r.j, r.i] <= box.min())
    c['psi_ours'] = vals; c['local_min_ours'] = ismin
    c['diff'] = c.psi_ours - c.psi_vishnu
    name = os.path.basename(f)
    for lab, m in (('all tropics', np.ones(len(c), bool)), ('South Asia 5-30N 60-100E', sa[ok].values)):
        d = c[m]
        if len(d) == 0:
            continue
        rel = (d['diff'].abs() / d.psi_vishnu.abs())
        print(f'\n[{name}] {lab}: {len(d)} points')
        print(f'  correlation ours vs Vishnu: {np.corrcoef(d.psi_ours, d.psi_vishnu)[0,1]:.5f}')
        print(f'  mean difference {d["diff"].mean():.3e}, median |difference| {d["diff"].abs().median():.3e} m2/s')
        print(f'  median relative |difference| {100*rel.median():.3f} %, 95th pct {100*rel.quantile(.95):.3f} %')
        print(f'  catalogue point is a local minimum (3x3) of our psi: {100*d.local_min_ours.mean():.1f} %')
        out.append(dict(file=name, region=lab, n=len(d), r=np.corrcoef(d.psi_ours, d.psi_vishnu)[0, 1], mean_diff=d['diff'].mean(),
                        median_abs_diff=d['diff'].abs().median(), median_rel_pct=100 * rel.median(), local_min_pct=100 * d.local_min_ours.mean()))
    c.to_csv(f'{ROOT}/data/psi_vs_vishnu_points_{Y}_{name.replace(".nc", "")}.csv', index=False)
pd.DataFrame(out).to_csv(f'{ROOT}/data/psi_vs_vishnu_summary_{Y}.csv', index=False)
print('\nsaved data/psi_vs_vishnu_summary_%d.csv' % Y)
