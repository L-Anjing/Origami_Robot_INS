"""Selected raw research baseline: explicit A common navigation, C relative update.

The C++ navigator never reads recorded poses; this module reconstructs/export shapes
and evaluates completed estimates for MATLAB. It does not feed scores back.
"""
import argparse
import csv
import json
import shutil
import subprocess
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from .audit import read_data
from .geometry import BODIES
from .kinematics import recover
def nearest(t, query):
 right=np.searchsorted(t,query).clip(1,len(t)-1);left=right-1
 return np.where(abs(t[right]-query)<abs(t[left]-query),right,left)

DEFAULT_OUTPUT=Path('results/single_cell_research_baseline')

def write_csv(path,header,rows):
 with path.open('w',newline='')as f:
  w=csv.writer(f);w.writerow(header);w.writerows(rows)

def export(folder):
 manifest=json.loads((folder/'baseline_manifest.json').read_text())
 if manifest['mode']!='C' or manifest['statistical_consistency']!='not_established':raise ValueError('Expected selected C research baseline')
 g=json.loads(Path('config/single_cell_geometry.json').read_text());(folder/'geometry_config.json').write_text(json.dumps(g,indent=2)+'\n')
 r=np.genfromtxt(folder/'imu_states.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
 if set(r['mode'])!={'C'}:raise ValueError('Research export must contain C only')
 t=r['time_s'].reshape(-1,4)[:,0];p=np.stack([r[a].reshape(-1,4)for a in ['px','py','pz']],axis=-1);v=np.stack([r[a].reshape(-1,4)for a in ['vx','vy','vz']],axis=-1)
 q=np.stack([r[a]for a in ['qx','qy','qz','qw']],axis=-1);R=Rotation.from_quat(q).as_matrix().reshape(-1,4,3,3)
 public=np.genfromtxt(folder/'common_navigation.csv',delimiter=',',names=True);assert np.allclose(public['time_s'],t,atol=1e-9,rtol=0)
 C=np.column_stack([public[a]for a in ['px','py','pz']]);CV=np.column_stack([public[a]for a in ['vx','vy','vz']]);delta=C-p.mean(axis=1)
 P1=[];P2=[];previous={};body_rows=[];reconstruction=[];consistency=0.
 for k,time in enumerate(t):
  poses,a,b,diag,previous=recover(g,p[k],R[k],previous);P1.append(a+delta[k]);P2.append(b+delta[k])
  reconstruction.append([diag['waist_seam_max_m'],max(z['position_residual_m']for z in diag.values()if isinstance(z,dict)),max(z['xml_limit_violation_rad']for z in diag.values()if isinstance(z,dict))])
  for name in BODIES:
   T=poses[name].copy();T[:3,3]+=delta[k];quat=Rotation.from_matrix(T[:3,:3]).as_quat();d=diag.get(name,{})
   body_rows.append([time,'C',name,*T[:3,3],quat[3],*quat[:3],*(a+delta[k]),*(b+delta[k]),diag['waist_seam_max_m'],d.get('position_residual_m',0),previous.get(name),d.get('xml_limit_violation_rad'),d.get('axis_residual'),d.get('angular_information'),d.get('determined')])
  for i,sensor in enumerate(g['sensors']):
   T=poses[sensor['body']];center=T[:3,3]+T[:3,:3]@np.array(sensor['center_B_m']);consistency=max(consistency,float(np.linalg.norm(center-p[k,i])))
 if consistency>1e-10:raise AssertionError('Exported instrumented-body pose does not preserve sensor center')
 P1=np.array(P1);P2=np.array(P2);reconstruction=np.array(reconstruction)
 # Read-only evaluation begins after all estimates and poses have been computed.
 T,truth_p,_,truth_R,W,_=read_data('data/v2/imu_datav2.csv');idx=nearest(T,t)
 nodes=np.genfromtxt('data/v2/node_positions.csv',delimiter=',',names=True);truth1=np.column_stack([nodes[f'node001_{a}_world_m']for a in 'xyz'])[idx]
 bg=np.stack([r[a].reshape(-1,4)for a in ['bgx','bgy','bgz']],axis=-1);omega=.5*(W[idx]+W[np.maximum(idx-1,0)])-bg
 rear=np.array([np.array(s['R_BI']).T@(np.array(g['bodies'][s['body']]['joint']['anchor'])-np.array(s['center_B_m']))for s in g['sensors'][:2]])
 V1=(v[:,:2]+np.einsum('niab,nib->nia',R[:,:2],np.cross(omega[:,:2],rear))).mean(axis=1)
 p1_from_hinges=(p[:,:2]+np.einsum('niab,ib->nia',R[:,:2],rear)).mean(axis=1)+delta
 reconstruction_parity=float(np.max(np.linalg.norm(P1-p1_from_hinges,axis=1)))
 if reconstruction_parity>1e-8:raise AssertionError('Unified P1 reconstruction disagrees with its two-anchor definition')
 nav=[]
 for k,time in enumerate(t):nav.append([time,'C',*P1[k],*V1[k],*truth1[k],np.linalg.norm(P1[k]-truth1[k]),*C[k],*CV[k]])
 write_csv(folder/'navigation.csv',['time_s','mode','p1_x','p1_y','p1_z','v1_x','v1_y','v1_z','truth_p1_x','truth_p1_y','truth_p1_z','position_error_m','centroid_x','centroid_y','centroid_z','centroid_vx','centroid_vy','centroid_vz'],nav)
 write_csv(folder/'kinematic_states.csv',['time_s','mode','body','px','py','pz','qw','qx','qy','qz','p1_x','p1_y','p1_z','p2_x','p2_y','p2_z','seam_residual_m','hinge_residual_m','joint_angle_rad','xml_limit_violation_rad','axis_residual','angular_information','kinematic_determined'],body_rows)
 print('Four-IMU navigation poses exported for MATLAB:', folder, flush=True)

def main():
 p=argparse.ArgumentParser(description='Four-IMU navigation and MATLAB pose export')
 p.add_argument('--output',type=Path,default=DEFAULT_OUTPUT)
 p.add_argument('--binary',default='build/v2/single_cell_navigation')
 p.add_argument('--reuse',action='store_true');a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
 if not a.reuse:subprocess.run([a.binary,str(a.output)],check=True)
 export(a.output)

if __name__=='__main__':main()
