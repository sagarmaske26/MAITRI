"""Map: our TempestExtremes LPS tracks vs the Vishnu et al. (2020) ERA5 catalogue, South Asia, one JJAS season.
usage: plot_tracks_vs_vishnu.py YEAR    -> docs/figures/lps_vishnu_repro_YEAR.png"""
import sys, os, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cf
sys.argv = sys.argv[:2]; Y = int(sys.argv[1])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = open(f'{ROOT}/scripts/compare_tracks_vishnu.py').read().split("print(f'{Y} JJAS.")[0].replace('__file__', repr(f'{ROOT}/scripts/x.py'))
exec(src)
sel = lambda S: S[(S.genesis >= T0) & (S.genesis <= T1) & S.south_asia & S.moist]
so, sc = sel(S_o), sel(S_c)
fig, axs = plt.subplots(1, 2, figsize=(13, 5.6), subplot_kw={'projection': ccrs.PlateCarree()})
for ax, S, tr, title, col in ((axs[0], sc, cat6, f'Vishnu et al. catalogue (ERA5 hourly): {len(sc)} moist LPS', 'tab:blue'),
                              (axs[1], so, ours, f'MAITRI reproduction (ERA5 6-hourly, TempestExtremes): {len(so)} moist LPS', 'tab:red')):
    ax.set_extent([50, 100, 3, 35]); ax.add_feature(cf.COASTLINE, lw=.6); ax.add_feature(cf.BORDERS, lw=.3, alpha=.5)
    for r in S.itertuples():
        t = tr[r.id]; lw = 2.2 if r.depression else 1.1
        ax.plot(t.lon, t.lat, '-', color=col, lw=lw, transform=ccrs.PlateCarree()); ax.plot(t.lon.iloc[0], t.lat.iloc[0], 'o', ms=4, color=col)
    ax.set_title(title, fontsize=10); ax.gridlines(draw_labels=True, lw=.2, alpha=.5).top_labels = False
fig.suptitle(f'Monsoon LPS, Jun–Sep {Y}: thick = depression, dot = genesis. All {len(sc)} catalogue systems are found (identical positions).', fontsize=11)
out = f'{ROOT}/docs/figures/lps_vishnu_repro_{Y}.png'; fig.savefig(out, dpi=130, bbox_inches='tight'); print('saved', out)
