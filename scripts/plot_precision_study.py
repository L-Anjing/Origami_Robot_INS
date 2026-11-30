"""Compare paired float32/float64 D3b experiments; output only three figures."""
import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
folder=Path(sys.argv[1])
def read(p):
    rows=list(csv.DictReader(p.open()))
    return {k:np.array([(float(r[k]) if r[k] != 'null' else np.nan) for r in rows]) for k in rows[0]}
a,b=[read(folder/f'metrics_{bits}.csv') for bits in (64,32)]
assert len(a['seed'])==30 and np.array_equal(a['seed'],b['seed'])
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False})
t64,t32=[read(folder/f'traj_{bits}.csv') for bits in (64,32)]
fig,ax=plt.subplots(figsize=(6,4),layout='constrained');ax.plot(t64['truth_x'],t64['truth_y'],label='Truth',color='black');
for t,label in [(t64,'D3b float64'),(t32,'D3b float32')]:ax.plot(t['x'],t['y'],label=label)
ax.set(xlabel='World X (m)',ylabel='World Y (m)',title='S0 trajectory | seed 42');ax.legend();ax.axis('equal');fig.savefig(folder/'traj.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4),layout='constrained')
for t,label in [(t64,'D3b float64'),(t32,'D3b float32')]:ax.plot(t['time'],t['error_m'],label=label)
ax.set(xlabel='Time (s)',ylabel='S0 position error (m)',title='Full noise + 2 s bias calibration | seed 42');ax.legend();fig.savefig(folder/'error.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(9,4),layout='constrained')
for data,label,color in [(a,'float64','#777777'),(b,'float32','#2479b5')]:
 axes[0].scatter(data['mean_us'],data['ate_m'],label=label,color=color,alpha=.5)
axes[0].set(xlabel='Host mean compute time/sample (us)',ylabel='S0 ATE (m)',title='30 seeds; not MCU execution time');axes[0].legend();axes[0].set_title(f"Numerically valid: f64 {sum(np.isfinite(a['ate_m']))}/30, f32 {sum(np.isfinite(b['ate_m']))}/30\nHost execution only")
keys=['ate_m','rpe_m','shape_s5_m'];labels=['S0 ATE','1 s RPE','S5 relative RMSE']
for i,key in enumerate(keys):
 delta=(b[key]/a[key]-1)*100
 axes[1].scatter(np.full(30,i),delta,alpha=.4,s=12)
if not np.isfinite(b['ate_m']).any():
 axes[1].text(.5,.5,'float32: no numerically valid runs\nAccuracy comparison unavailable',ha='center',va='center',transform=axes[1].transAxes)
axes[1].axhline(0,color='gray',lw=.7);axes[1].set(xticks=range(3),xticklabels=labels,ylabel='float32 change from float64 (%)',title='Paired accuracy change')
fig.savefig(folder/'accuracy_cost.png',dpi=180);plt.close(fig)
for key in keys+['mean_us']:
 valid=np.isfinite(b[key])
 print(key,'f64 mean',a[key].mean(),'f32 completed',sum(valid),
       'max paired relative %',max(abs((b[key][valid]/a[key][valid]-1)*100)) if valid.any() else 'unavailable')
