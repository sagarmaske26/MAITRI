"""Summary of the Vishnu et al. (2020) LPS reproduction 2000-2018 (data/lps_vishnu_repro_summary.csv, scripts/compare_tracks_vishnu.py):
per-year counts (ours vs Vishnu ERA5 catalogue), hit ratio and CSI for South Asian moist LPS, + all-year totals.
Outputs docs/figures/lps_vishnu_repro_2000_2018.png and data/lps_vishnu_repro_table_2000_2018.csv; prints a markdown table."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
S = pd.read_csv(f'{R}/data/lps_vishnu_repro_summary.csv')
m = S[S.set == 'South Asia, moist LPS only'].sort_values('year').copy()
nh = S[S.set == 'Northern Hemisphere, genesis in JJAS'].set_index('year')
m['nh_csi'] = m.year.map(nh.csi)
tot_hit = m.hits.sum() / m.n_vishnu.sum(); tot_far = m.false_alarms.sum() / m.n_ours.sum()
tot_csi = m.hits.sum() / (m.hits.sum() + ((m.n_ours - m.hits).sum() + (m.n_vishnu - m.hits).sum()) / 2)
m[['year', 'n_vishnu', 'n_ours', 'hits', 'hit_ratio', 'false_alarms', 'far', 'csi', 'n_dep_vishnu', 'n_dep_ours', 'nh_csi']].to_csv(
    f'{R}/data/lps_vishnu_repro_table_2000_2018.csv', index=False)
print('| Year | Vishnu | ours | found | hit % | extra | CSI | depressions V/ours | NH CSI |\n|---|---|---|---|---|---|---|---|---|')
for r in m.itertuples():
    print(f'| {r.year} | {r.n_vishnu} | {r.n_ours} | {r.hits} | {100*r.hit_ratio:.0f} | {r.false_alarms} | {r.csi:.2f} | {r.n_dep_vishnu}/{r.n_dep_ours} | {r.nh_csi:.2f} |')
print(f'| **all {len(m)} yrs** | {m.n_vishnu.sum()} | {m.n_ours.sum()} | {m.hits.sum()} | {100*tot_hit:.0f} | {m.false_alarms.sum()} | {tot_csi:.2f} | '
      f'{m.n_dep_vishnu.sum()}/{m.n_dep_ours.sum()} | {nh.csi.mean():.2f} (mean) |')
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
x = m.year.values
ax[0].bar(x - 0.2, m.n_vishnu, 0.4, label='Vishnu et al. catalogue (ERA5 hourly)', color='#1f77b4')
ax[0].bar(x + 0.2, m.n_ours, 0.4, label='MAITRI reproduction (ERA5 6-hourly)', color='#d62728')
ax[0].set_title('South Asian moist LPS per JJAS (genesis 5–30N, 50–100E)'); ax[0].legend(fontsize=8); ax[0].set_xticks(x[::2])
ax[1].plot(x, 100 * m.hit_ratio, 'o-', label='catalogue LPS found by us (%)', color='#2ca02c')
ax[1].plot(x, 100 * m.csi, 's-', label='CSI × 100', color='#9467bd')
ax[1].axhline(83, ls='--', color='grey', lw=1); ax[1].text(x[0], 84, 'Vishnu 2020: their ERA5 vs hand analysis, CSI 0.83', fontsize=7, color='grey')
ax[1].set_ylim(50, 102); ax[1].set_title(f'Agreement per year (all years: found {100*tot_hit:.0f} %, CSI {tot_csi:.2f})')
ax[1].legend(fontsize=8, loc='lower left'); ax[1].set_xticks(x[::2])
fig.tight_layout(); out = f'{R}/docs/figures/lps_vishnu_repro_2000_2018.png'; fig.savefig(out, dpi=130); print('saved', out)
