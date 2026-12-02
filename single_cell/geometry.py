"""Read-only MJCF geometry and analytic hinge kinematics (no simulation)."""
import json
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation

SENSORS = ['plate_top_right2', 'plate_bottom_right2', 'plate_top_right3', 'plate_bottom_right3']
BODIES = ['rear_plate', *SENSORS[:2], 'plate_mid3top', 'plate_mid3bottom', *SENSORS[2:], 'front_support']

def vec(e, key, default='0 0 0'):
    return np.fromstring(e.get(key, default), sep=' ')

def transform(e):
    T = np.eye(4)
    q = vec(e, 'quat', '1 0 0 0')
    T[:3, :3] = Rotation.from_quat(q[[1, 2, 3, 0]]).as_matrix()
    T[:3, 3] = vec(e, 'pos')
    return T

def point(T, p):
    return T[:3, :3] @ p + T[:3, 3]

def hinge_transform(body, angle):
    T = np.array(body['rest_transform'])
    j = body['joint']; a = np.array(j['anchor']); R = Rotation.from_rotvec(np.array(j['axis'])*angle).as_matrix()
    H = np.eye(4); H[:3, :3] = R; H[:3, 3] = a-R@a
    return T@H

def forward(g, angles=None):
    poses = {}; angles = angles or {}
    for name, b in g['bodies'].items():
        T = hinge_transform(b, angles.get(name, 0)) if 'joint' in b else np.array(b['rest_transform'])
        poses[name] = poses.get(b['parent'], np.eye(4))@T
    return poses

def axis_line(T, j):
    return point(T, j['anchor']), T[:3,:3]@j['axis']

def extract(xml, mounting=None):
    if mounting is None:
        mounting = json.loads((Path(__file__).resolve().parents[1]/"config/single_cell_mounting.json").read_text())
    root = ET.parse(xml).getroot(); g = {'source_xml': str(Path(xml).resolve()), 'units': 'm', 'bodies': {}}
    meshes = {m.get('name'): {'vertices':vec(m,'vertex').reshape(-1,3).tolist(), 'faces':vec(m,'face').astype(int).reshape(-1,3).tolist()} for m in root.findall('./asset/mesh')}
    def walk(e, parent):
        for b in e.findall('body'):
            n=b.get('name')
            if n not in BODIES+['loop_front_closure']: continue
            d={'parent':parent,'rest_transform':transform(b).tolist()}
            j=b.find('joint')
            if j is not None:
                axis=vec(j,'axis'); axis/=np.linalg.norm(axis)
                d['joint']={'name':j.get('name'),'anchor':vec(j,'pos').tolist(),'axis':axis.tolist(),'range':vec(j,'range').tolist()}
            geom=b.find("geom[@type='mesh']")
            if geom is not None:
                d.update(mesh=meshes[geom.get('mesh')], color=vec(geom,'rgba','0.8 0.8 0.8 1')[:3].tolist())
                # All supplied mesh geoms are identity. Keep this explicit in the exported vertices.
                d['mesh']['vertices']=[point(transform(geom),v).tolist() for v in d['mesh']['vertices']]
            g['bodies'][n]=d; walk(b,n)
    walk(root.find('worldbody'),'world'); poses=forward(g)
    g['sensors']=[]
    for n in SENSORS:
        vertices=np.array(g['bodies'][n]['mesh']['vertices'])
        # Area centroid of the thin plate's planar polygon, not duplicate STL vertex average.
        xy=np.unique(np.round(vertices[:,:2],9),axis=0)
        from scipy.spatial import ConvexHull
        poly=xy[ConvexHull(xy).vertices]; nxt=np.roll(poly,-1,axis=0)
        cross=poly[:,0]*nxt[:,1]-nxt[:,0]*poly[:,1]
        center=np.r_[np.sum((poly+nxt)*cross[:,None],axis=0)/(3*cross.sum()),(vertices[:,2].min()+vertices[:,2].max())/2]
        R_BI = np.array(mounting['R_BI_by_body'][n], dtype=float)
        R_WI0 = poses[n][:3,:3] @ R_BI
        q0 = Rotation.from_matrix(R_WI0).as_quat()
        g['sensors'].append({'body':n,'center_B_m':center.tolist(),'R_BI':R_BI.tolist(),'p_W0_m':point(poses[n],center).tolist(), 'q_WI_xml_default_wxyz':q0[[3,0,1,2]].tolist()})
    # Two MJCF connect anchors are specified in body1's LOCAL frame.
    seams=root.findall("./equality/connect")
    seam_points=[point(poses[s.get('body1')],vec(s,'anchor')) for s in seams]
    origin=seam_points[0]; direction=seam_points[1]-origin; direction/=np.linalg.norm(direction)
    pivots=[]; checks=[]
    for mid,adjacent in [('plate_mid3top','plate_top_right3')]:
        # Left diagonal: joint on mid top. Right diagonal: joint on top right3.
        for b in [mid,adjacent]:
            p,a=axis_line(poses[b],g['bodies'][b]['joint'])
            x=np.linalg.lstsq(np.column_stack((a,-direction)),origin-p,rcond=None)[0]
            pivot=p+x[0]*a; pivots.append(pivot)
            checks.append(float(np.linalg.norm(pivot-(origin+x[1]*direction))))
    g['pivots_W0_m']=np.array(pivots).tolist(); g['axis_intersection_error_m']=checks
    for i,s in enumerate(g['sensors']):
        T = poses[s['body']]
        s['pivot_B_m'] = point(np.linalg.inv(T), pivots[i//2]).tolist()
        s['pivot_lever_I_m'] = (np.array(s['R_BI']).T @ (np.array(s['pivot_B_m'])-s['center_B_m'])).tolist()
    g['waist_length_m']=float(np.linalg.norm(pivots[1]-pivots[0]))
    # P1 is the midpoint of the two rear hinge anchors, fixed in rear_plate.
    rear=poses['rear_plate']; anchors=[point(poses[n],g['bodies'][n]['joint']['anchor']) for n in SENSORS[:2]]
    g['P1_rear_B_m']=point(np.linalg.inv(rear),np.mean(anchors,axis=0)).tolist()
    g['P2_midtop_B_m']=point(np.linalg.inv(poses['plate_mid3top']),np.mean(seam_points,axis=0)).tolist()
    g['closure_loop_to_front']= (np.linalg.inv(poses['loop_front_closure'])@poses['front_support']).tolist()
    g['mounting_source'] = mounting['source']
    g['provider_initial_positions_W_m'] = mounting['provider_initial_positions_W_m']
    g['kinematic_reconstruction'] = {'enforce_xml_joint_limits': False, 'reason': 'The recording uses an unfolded reference; recovered angles outside the supplied XML rest limits are reported, not silently clamped or treated as model-valid.'}
    g['notes']={'measurement_axes':'Fixed IMU-to-own-body rotations use unfolded measurement reference; R_WI=R_WB R_BI; quaternions wxyz', 'P1':'midpoint of rear diagonal hinge anchors; distinct from virtual P1prime', 'connect':'two local anchors in plate_mid3top; ideal seam is a hinge; XML equality is compliant'}
    return g

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(); p.add_argument('xml'); p.add_argument('output'); a=p.parse_args()
    g=extract(a.xml); Path(a.output).parent.mkdir(parents=True,exist_ok=True)
    Path(a.output).write_text(json.dumps(g,indent=2)+'\n')
    print(json.dumps({k:g[k] for k in ['sensors','pivots_W0_m','waist_length_m','axis_intersection_error_m','P1_rear_B_m']},indent=2))
