"""Render the native benchmark CSV; run from the repository root."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root = Path(__file__).resolve().parents[1]
out = root / 'results/imu_scaling'
rows = list(csv.DictReader((out/'raw.csv').open()))
a = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
assert len(rows) == 120, 'Incomplete benchmark'
assert max(a['layout_position_delta_m']) < 1e-8
assert max(a['layout_cov_max_delta']) < 1e-8
plt.rcParams.update({'font.size':11, 'axes.spines.top':False,'axes.spines.right':False})
x = np.arange(1,7)
def values(key, compact):
    return np.array([a[key][(a['imus']==n)&(a['compact']==compact)] for n in x])
fig, axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
for compact,label,color in [(0,'Existing: fixed 90 states','#999999'),(1,'Compact: 15N states','#2479b5')]:
    v=values('amortized_us',compact)
    axes[0].plot(x,np.median(v,axis=1),'o-',label=label,color=color)
    axes[0].fill_between(x,np.min(v,axis=1),np.max(v,axis=1),color=color,alpha=.13)
axes[0].set(ylabel='Mean compute time per sample (us)',xlabel='Number of IMUs',title='1000 Hz propagation + 100 Hz hinge updates',xticks=x)
axes[0].legend(fontsize=9)
for key,label in [('prop_us','Propagation'),('update_us','Constraint update')]:
    axes[1].plot(x,np.median(values(key,1),axis=1),'o-',label=label)
axes[1].set(ylabel='Mean time per call (us)',xlabel='Number of IMUs',title='Compact filter: cost breakdown',xticks=x)
axes[1].legend()
fig.suptitle('Native CPU cost | i7-14650HX, C++ Release, double | bands: 10-run range',fontsize=12)
fig.savefig(out/'timing.png',dpi=180);plt.close(fig)
fig, axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for ax,key,scale,label in [(axes[0],'position_rmse_m',1000,'S0 position RMSE (mm)'),(axes[1],'attitude_rmse_deg',1,'S0 attitude RMSE (deg)')]:
    v=values(key,1)*scale
    for j in range(10): ax.plot(x,v[:,j],color='#2479b5',alpha=.17,lw=.8)
    ax.errorbar(x,v.mean(axis=1),yerr=v.std(axis=1,ddof=1),fmt='o-',capsize=4,color='#2479b5',label='Mean +/- seed SD')
    ax.set(xlabel='Number of IMUs',ylabel=label,xticks=x)
    ax.legend()
fig.suptitle('Accuracy vs simulation truth | 10.864 s, full noise, 10 paired seeds',fontsize=12)
fig.savefig(out/'accuracy.png',dpi=180);plt.close(fig)
with (out/'summary.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['imus','dimension','P_KiB_double','fixed90_us','compact_us','prop_us','update_us','position_rmse_mm_mean','position_rmse_mm_sd','attitude_rmse_deg_mean','attitude_rmse_deg_sd'])
    for i,n in enumerate(x):
        p=values('position_rmse_m',1)[i]*1000;q=values('attitude_rmse_deg',1)[i]
        w.writerow([n,15*n,(15*n)**2*8/1024,np.median(values('amortized_us',0)[i]),np.median(values('amortized_us',1)[i]),np.median(values('prop_us',1)[i]),np.median(values('update_us',1)[i]),p.mean(),p.std(ddof=1),q.mean(),q.std(ddof=1)])
print((out/'summary.csv').read_text())
print('Max layout differences:', max(a['layout_position_delta_m']), max(a['layout_cov_max_delta']))
