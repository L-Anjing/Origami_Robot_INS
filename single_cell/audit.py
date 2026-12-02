"""Evaluate record conventions and model mismatch without feeding truth to INS."""
import json
import numpy as np
from scipy.spatial.transform import Rotation

def read_data(path):
    d=np.genfromtxt(path,delimiter=',',names=True)
    t=d['time_s']; n=len(t)
    p=np.stack([np.column_stack([d[f'imu{i}_p{a}_world_m'] for a in 'xyz']) for i in range(4)],axis=1)
    q=np.stack([np.column_stack([d[f'imu{i}_q{a}'] for a in 'wxyz']) for i in range(4)],axis=1)
    gyro=np.stack([np.column_stack([d[f'imu{i}_g{a}_rad_s'] for a in 'xyz']) for i in range(4)],axis=1)
    force=np.stack([np.column_stack([d[f'imu{i}_a{a}_m_s2'] for a in 'xyz']) for i in range(4)],axis=1)
    if not np.all(np.diff(t)>0) or not np.isfinite(np.r_[t,p.ravel(),q.ravel(),gyro.ravel(),force.ravel()]).all():
        raise ValueError('Nonfinite or nonmonotonic four-IMU data')
    if np.max(np.abs(np.linalg.norm(q,axis=2)-1))>1e-3:
        raise ValueError('Logged quaternion norm is inconsistent with wxyz attitude records')
    R=Rotation.from_quat(q[:,:,[1,2,3,0]].reshape(-1,4)).as_matrix().reshape(n,4,3,3)
    return t,p,q,R,gyro,force
