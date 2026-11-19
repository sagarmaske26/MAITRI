import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf
R='/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'; OUT='/tmp/claude-2168/-scratch-deleted-monthly-sagar/d4934997-0894-4d36-9f1c-766ebd9f43da/scratchpad'
sys.argv=['x','full','--years','2001-2011']
exec(open(f'{R}/scripts/compare_lps_variants.py').read().split("out = []")[0])
T=pd.read_csv(f'{R}/data/lps_compare/compare_vs_vishnu_2001_2011.csv')
Y=2006
fig,axs=plt.subplots(1,4,figsize=(22,5.6),subplot_kw=dict(projection=ccrs.PlateCarree()))
def base(ax,title):
    ax.set_extent([55,105,0,35]); ax.add_feature(cf.LAND,fc='0.93'); ax.coastlines(lw=.6); ax.add_feature(cf.BORDERS,lw=.3,ec='.5')
    ax.plot([60,100,100,60,60],[5,5,30,30,5],'k:',lw=.8); ax.set_title(title,fontsize=10.5,loc='left')
def draw(ax,df,ids,col,lw=1.4):
    for i in ids:
        t=df[df.track_id==i]; ax.plot(t.lon,t.lat,color=col,lw=lw); ax.plot(t.lon.iloc[0],t.lat.iloc[0],'o',color=col,ms=4)
v=season(V,Y); vall=genesis_box(v); vflag=v.groupby('track_id').moist.first(); vm=[i for i in vall if vflag[i]]
base(axs[0],f'(a) Vishnu ERA5, JJAS {Y}\nblue = moist LPS ({len(vm)})'); draw(axs[0],v,vm,'tab:blue',1.8)
for ax,(name,f,lab) in zip(axs[1:],[('v1','data/lps_hb_tracks_2006.csv','(b) v1 (old)'),('full','data/lps_compare/lps_hb_full_2006.csv','(c) v2 full resolution'),('t42','data/lps_compare/lps_hb_t42_2006.csv','(d) v2 T42')]):
    d=season(pd.read_csv(f'{R}/{f}',parse_dates=['time']),Y); ours=genesis_box(d); mo,mv=match(d,ours,v,vm)
    none=[i for i in ours if i not in mo]
    base(ax,f'{lab}: {len(ours)} systems\nblue = also in Vishnu ({len(mo)}), grey = only ours ({len(none)})\nVishnu moist found: {len(mv)}/{len(vm)}')
    draw(ax,d,none,'0.55',1.0); draw(ax,d,list(mo),'tab:blue',1.8)
fig.savefig(f'{OUT}/lps_v2_1_maps_2006.png',dpi=120,bbox_inches='tight')

fig,axs=plt.subplots(1,2,figsize=(15,4.8))
yrs=sorted(T.year.unique()); x=np.arange(len(yrs)); w=.27
for k,(var,c) in enumerate([('full','tab:orange'),('t42','tab:green')]):
    s=T[T.variant==var].set_index('year').reindex(yrs)
    axs[0].bar(x+(k-1)*w,s.ours,w,color=c,label=f'v2 {var}')
    axs[1].plot(yrs,s.hit_moist/s.vishnu_moist,'o-',color=c,label=f'v2 {var} (11-yr: {s.hit_moist.sum()/s.vishnu_moist.sum():.0%})')
s=T[T.variant=='full'].set_index('year').reindex(yrs)
axs[0].bar(x+w,s.vishnu_all,w,color='tab:blue',label='Vishnu ERA5 (all)')
axs[0].axhline(16,color='k',ls='--',lw=1); axs[0].text(len(yrs)-.5,16.4,'HB15 paper ~16/summer',ha='right',fontsize=9)
axs[0].set_xticks(x); axs[0].set_xticklabels(yrs); axs[0].set_ylabel('systems starting in 60-100E, 5-30N (JJAS)'); axs[0].legend(frameon=False,fontsize=9)
axs[0].set_title('(a) How many systems per summer',loc='left')
axs[1].set_ylim(0,1); axs[1].set_ylabel("share of Vishnu's moist LPS we also find"); axs[1].legend(frameon=False,fontsize=9); axs[1].set_title('(b) How many real systems we catch',loc='left')
for a in axs: a.spines[['top','right']].set_visible(False)
fig.savefig(f'{OUT}/lps_v2_2_counts_2001_2011.png',dpi=120,bbox_inches='tight'); print('ok')
