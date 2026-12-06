import pandas as pd,matplotlib.pyplot as plt
a=pd.read_csv('nist_sampling_results.csv')
b=pd.read_csv('nist_sampling_ci01.csv')
fig,axs=plt.subplots(1,2,figsize=(8.5,3.55),layout='constrained')
for j,(key,label) in enumerate([('area_fraction','Window area (% of map)'),('area_mm2','Window area (mm²)')]):
 ax=axs[j]
 for i,(name,grp) in enumerate(a[a.relative_aspect==1].groupby('map')):
  tag=name.split('_')[0]
  g=grp[grp.target_fraction<1].sort_values(key); x=g[key]*(100 if j==0 else 1)
  ax.plot(x,g.p90_error,marker=['o','s','^'][i],linewidth=1.6,label=tag)
  if j==0:
   h=b[(b['map']==name)&(b.relative_aspect==1)&(b.target_fraction<1)].sort_values(key)
   ax.plot(100*h[key],h.p90_error,ls=':',linewidth=1.25,color=f'C{i}')
 ax.set(xscale='log',xlabel=label,ylabel='90th-percentile tensor error' if j==0 else None)
 ax.grid(alpha=.22); ax.legend(frameon=False)
fig.savefig('texture_window_sensitivity.png',dpi=220,bbox_inches='tight')
