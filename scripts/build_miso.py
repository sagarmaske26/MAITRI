"""Build the MISO layer for a season: GPCP 1997-2020 -> band-pass -> regression on IITM index (JJAS 1998-2020)
-> daily MISO rain + tracked wet/dry band objects. usage: build_miso.py YEAR"""
import sys, pickle, numpy as np, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import miso
Y = int(sys.argv[1]); R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
pr = miso.read_gpcp_1dd('/scratch/deleted_monthly/sagar/raw_datasets/GPCP_1DD_v1.3')
filt = miso.bandpass_anomaly(pr)
idx = miso.read_miso_index('/scratch/deleted_monthly/sagar/data_whiplash/miso_index_official.csv')
A, B, R2, n = miso.fit_regression_maps(filt, idx)
dom = R2.sel(lat=slice(-12.5, 30.5), lon=slice(60.5, 95.5))
print(f'regression on {n} JJAS days; mean R2 in MISO domain {float(dom.mean()):.2f}', flush=True)
if Y <= 2020:
    idx_y, src, per = idx, 'IITM official (Suhas et al. 2013)', ('05-01', '10-31')
else:   # official index ends 2020 -> our GPCP reproduction of the same recipe (scripts/build_miso_index_gpcp.py)
    idx_y = miso.read_miso_index(f'{R}/data/miso_index_gpcp.csv'); src = 'GPCP reproduction of Suhas et al. 2013 (data/miso_index_gpcp.csv)'; per = ('06-01', '09-30')  # our index: JJAS only
print('MISO index source:', src, flush=True)
mr = miso.miso_rain(A, B, idx_y, f'{Y}-{per[0]}', f'{Y}-{per[1]}')
sigma = miso.filtered_sigma(filt)
wet, dry, ch = miso.track_miso(mr, sigma)
wet0, dry0, ch0 = miso.track_miso_v0(mr, threshold=2.0)
pickle.dump(ch0, open(f'{R}/data/miso_objects_{Y}_v0.pkl', 'wb'))
ds = xr.Dataset({'miso_rain': mr, 'MISO_wet_Objects': (mr.dims, wet), 'MISO_dry_Objects': (mr.dims, dry),
                 'regA': A, 'regB': B, 'R2': R2, 'sigma_filtered_jjas': sigma,
                 'MISO_wet_Objects_v0': (mr.dims, wet0), 'MISO_dry_Objects_v0': (mr.dims, dry0)}, attrs={'miso_index_source': src})
ds.to_netcdf(f'{R}/data/miso_layer_{Y}.nc')
pickle.dump(ch, open(f'{R}/data/miso_objects_{Y}.pkl', 'wb'))
for kind in ('wet', 'dry'):
    print(kind, 'bands:', len(ch[kind]))
    for k, c in ch[kind].items():
        t = c['times']; print(f"  #{k}: {str(t[0])[:10]} -> {str(t[-1])[:10]} ({c['lifetime_days']} d), centroid lat {c['track'][0,0]:.1f} -> {c['track'][-1,0]:.1f}, northward {c['northward_speed_deg_per_day']:+.2f} deg/day, max area {c['area_km2'].max()/1e6:.1f} M km2")
