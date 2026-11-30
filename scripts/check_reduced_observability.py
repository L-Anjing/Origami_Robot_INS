"""Instantaneous auxiliary-input rank, not full temporal state observability.
Uses only MJCF geometry and prescribed legal configurations, never motion truth.
"""
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import csv
root=Path(__file__).resolve().parents[1]
xml=ET.parse(root/'robot/zbot_crack_L2.xml')
body=xml.find('.//body[@name="plate0"]')
links=[];axes=[]
for j in range(5):
 body=body.find('body')
 links.append(np.fromstring(body.attrib['pos'],sep=' '))
 joint=body.find('joint');axes.append(np.fromstring(joint.attrib['axis'],sep=' '))
 assert np.linalg.norm(np.fromstring(joint.get('pos','0 0 0'),sep=' '))==0
links=np.array(links);axes=np.array(axes)
def skew(v):
 x,y,z=v;return np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
def fk(theta):
 pos=[np.zeros(3)];rot=[np.eye(3)]
 for j,t in enumerate(theta):
  pos.append(pos[-1]+rot[-1]@links[j]);K=skew(axes[j]);rot.append(rot[-1]@(np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K))
 return np.array(pos),np.array(rot)
def ranks(A):
 s=np.linalg.svd(A,compute_uv=False);rank=np.linalg.matrix_rank(A,tol=1e-10)
 return rank,float(s[rank-1]) if rank else 0
out=root/'results/embedded_estimators/diagnostics';out.mkdir(parents=True,exist_ok=True)
rows=[]
for name,theta in [('straight',np.zeros(5)),('folded',np.array([.3,.5,.9,1.2,.7]))]:
 p,R=fk(theta)
 for n in [2,6]:
  gyro=np.zeros((3*n,3+n-1));acc=np.zeros((3*n,6+n-1))
  for i in range(n):
   gyro[3*i:3*i+3,:3]=R[i].T
   acc[3*i:3*i+3,:3]=R[i].T;acc[3*i:3*i+3,3:6]=-R[i].T@skew(p[i])
   for j in range(i):
    gyro[3*i:3*i+3,3+j]=R[i].T@R[j+1]@axes[j]
    acc[3*i:3*i+3,6+j]=R[i].T@np.cross(R[j+1]@axes[j],p[i]-p[j+1])
  for kind,A in [('gyro_omega_nu',gyro),('accel_f_alpha_nudot',acc)]:
   rank,small=ranks(A);rows.append([name,n,kind,*A.shape,rank,A.shape[1]-rank,small])
 # H69 peripheral residuals: alpha_S1(3), alpha_S3(3), nu_dot_01/34/45(3).
 hybrid=np.zeros((9,9))
 for k,i in enumerate([0,4,5]):
  anchor=1 if i==0 else 3;start=0 if i==0 else 3
  rho=R[anchor].T@(p[i]-p[anchor]);A=R[i].T@R[anchor]
  hybrid[3*k:3*k+3,start:start+3]=-A@skew(rho)
  if i==0:hybrid[3*k:3*k+3,6]=A@(-np.cross(axes[0],rho))
  if i==5:hybrid[3*k:3*k+3,7]=R[i].T@np.cross(R[4]@axes[3],p[5]-p[4])
 rank,small=ranks(hybrid);rows.append([name,6,'H69_peripheral_alpha_nudot',*hybrid.shape,rank,9-rank,small])
with (out/'instantaneous_ranks.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['configuration','imus','map','rows','columns','rank','nullity','smallest_nonzero_singular_value']);w.writerows(rows)
print((out/'instantaneous_ranks.csv').read_text())
