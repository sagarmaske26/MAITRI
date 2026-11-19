"""India ARs following Mahto et al. (2023) (moaap_india/ar_india.py).
Step 1 (once): 85th-percentile threshold per grid cell and calendar day from daily IVT 1980-2020 -> data/ivt_p85_1980_2020.nc
Step 2: detect ARs for a season -> data/ar_india_YEAR.nc (labels) + data/ar_india_YEAR.csv (one row per AR-day)
usage: run_ar_india.py YEAR [T0 T1]   (default Jun-Sep)"""
import sys, os, glob, xarray as xr
sys.path.insert(0, '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india')
from moaap_india import ar_india as A

R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
Y = sys.argv[1]
t0 = sys.argv[2] if len(sys.argv) > 2 else f'{Y}-06-01'
t1 = sys.argv[3] if len(sys.argv) > 3 else f'{Y}-09-30'
thr_f = f'{R}/data/ivt_p85_1980_2020.nc'
if not os.path.exists(thr_f):
    files = [f'{R}/data/ivt_daily/ivt_daily_{y}.nc' for y in range(1980, 2021)]
    missing = [f for f in files if not os.path.exists(f)]
    assert not missing, f'missing daily IVT: {missing}'
    ivt = xr.open_mfdataset(files, combine='by_coords')['ivt'].load()
    A.daily_threshold(ivt).to_netcdf(thr_f)
    print('threshold saved', thr_f, flush=True)
thr = xr.open_dataarray(thr_f)
ds = xr.open_dataset(f'{R}/data/ivt_daily/ivt_daily_{Y}.nc').sel(time=slice(t0, t1)).load()
india = A.india_mask('/scratch/deleted_monthly/sagar/raw_datasets/IMD_0.25_rain/IMD_rainfall_1901_2024_daily.nc',
                     ds.latitude.values, ds.longitude.values)
lab, tab = A.detect_ars(ds, thr, india)
lab.to_dataset().to_netcdf(f'{R}/data/ar_india_{Y}.nc')
tab.to_csv(f'{R}/data/ar_india_{Y}.csv', index=False)
print(f'{len(tab)} AR-days in {t0}..{t1} ({tab.time.nunique() if len(tab) else 0} distinct days)')
print(tab.round(1).to_string())
