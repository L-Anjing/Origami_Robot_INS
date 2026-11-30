"""Compare seed42 state/covariance snapshots emitted by precision_study."""
import csv,sys
from pathlib import Path
import numpy as np
ref=Path(sys.argv[1]);candidate=Path(sys.argv[2]);out=Path(sys.argv[3])
def read(path):
 a=np.fromfile(path,dtype=np.float64);i=0;records=[]
 while i<len(a):
  t,n=a[i:i+2];i+=2;n=int(n)
  state=a[i:i+96].reshape(6,16);i+=96
  P=a[i:i+n*n].reshape(n,n);i+=n*n
  records.append((t,state,P))
 return records
r=read(ref/'state_cov_64.bin');s=read(candidate/'state_cov_32.bin')
rows=[]
for (t,x,P),(u,y,Q) in zip(r,s):
 assert abs(t-u)<1e-12
 dots=np.clip(np.abs(np.sum(x[:,6:10]*y[:,6:10],axis=1))/(np.linalg.norm(x[:,6:10],axis=1)*np.linalg.norm(y[:,6:10],axis=1)),0,1)
 rows.append([t,np.max(np.linalg.norm(x[:,:3]-y[:,:3],axis=1)),np.max(np.linalg.norm(x[:,3:6]-y[:,3:6],axis=1)),np.max(2*np.arccos(dots)),np.max(np.abs(x[:,10:]-y[:,10:])),np.linalg.norm(P-Q),np.max(np.abs(P-Q)),np.linalg.norm(P-Q)/np.linalg.norm(P)])
with out.open('w') as f:
 w=csv.writer(f);w.writerow(['time_s','max_node_position_delta_m','max_node_velocity_delta_m_s','max_node_attitude_delta_rad','max_bias_component_delta','covariance_frobenius_delta','covariance_max_component_delta','covariance_relative_frobenius_delta']);w.writerows(rows)
print('snapshots',len(rows),'maximum differences',np.max(np.array(rows)[:,1:],axis=0))

# Conditioning uses the double reference covariance; no inverse or eigenvalue
# clipping is fed back into any estimator.
import json
config=json.loads((Path(__file__).resolve().parents[1]/'config/multi_imu_eskf.json').read_text())
v=config['robot']['eskf']['initial_std']
scale=np.tile(np.repeat([v['position_m'],v['velocity_m_s'],np.deg2rad(v['attitude_deg']),v['gyro_bias_rad_s'],v['accel_bias_m_s2']],3),6)
condition=[]
for t,state,P in r:
 Y=P/np.outer(scale,scale);Z=Y.copy()
 for i in range(1,6):Z[15*i:15*i+6,:]-=Z[:6,:]
 for i in range(1,6):Z[:,15*i:15*i+6]-=Z[:,:6]
 physical=float(np.linalg.cond(P));scaled=float(np.linalg.cond(Y));relative=float(np.linalg.cond(Z))
 condition.append([t,physical,scaled,relative,np.sqrt(physical)])
with (out.parent/'covariance_conditioning.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['time_s','physical_P_condition2','scaled_P_condition2','common_difference_scaled_P_condition2','physical_factor_theoretical_condition2']);w.writerows(condition)
print('Final covariance conditioning:',condition[-1])
