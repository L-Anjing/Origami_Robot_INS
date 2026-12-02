"""Recover uninstrumented plates from estimated plate poses only."""
import numpy as np
from scipy.spatial.transform import Rotation
from .geometry import point, hinge_transform, forward, SENSORS


def recover(g, positions, rotations, previous=None):
    poses={}
    for i,s in enumerate(g['sensors']):
        T=np.eye(4); T[:3,:3]=rotations[i]@np.array(s['R_BI']).T
        T[:3,3]=positions[i]-T[:3,:3]@s['center_B_m']; poses[s['body']]=T
    # Each missing plate is located by two nonparallel incident hinge axes.
    # The first hinge leaves one rotation; the second selects it analytically.
    diagnostics={}; angles={}; previous=previous or {}
    def solve(name, known1, child1, known2, child2, loop=False):
        b1=g['bodies'][child1]; b2=g['bodies'][child2]
        def candidate(q):
            H=hinge_transform(b1,q)
            return poses[known1]@H if child1==name else poses[known1]@np.linalg.inv(H)
        a2=np.array(b2['joint']['anchor']); u2=np.array(b2['joint']['axis'])
        rest2=np.array(b2['rest_transform'])
        if child2==known2: # unknown is parent
            anchor_unknown=point(rest2,a2); axis_unknown=rest2[:3,:3]@u2
            anchor_known=a2; axis_known=u2
        else: # unknown is child (front/loop assembly)
            anchor_unknown=a2; axis_unknown=u2
            if loop:
                C=np.array(g['closure_loop_to_front'])
                anchor_unknown=point(np.linalg.inv(C),a2); axis_unknown=C[:3,:3].T@u2
            anchor_known=point(rest2,a2); axis_known=rest2[:3,:3]@u2
        target=point(poses[known2],anchor_known); axis_target=poses[known2][:3,:3]@axis_known
        def residual(q):
            T=candidate(q)
            return np.r_[(point(T,anchor_unknown)-target)/(np.sqrt(2)*.05), T[:3,:3]@axis_unknown-axis_target]
        f=[np.dot(residual(q),residual(q)) for q in [0,np.pi,np.pi/2,-np.pi/2]]
        A=(f[0]-f[1])/2; B=(f[2]-f[3])/2
        amplitude=np.hypot(A,B)
        q=np.arctan2(B,A)+np.pi
        ref=previous.get(name,0.); q+=2*np.pi*np.round((ref-q)/(2*np.pi))
        limits=b1['joint']['range']
        violation=float(max(limits[0]-q,q-limits[1],0))
        if g.get('kinematic_reconstruction',{}).get('enforce_xml_joint_limits',True):
            q=float(np.clip(q,*limits))
        T=candidate(q)
        # Least-squares translation shares any incompatible anchor separation
        # equally between the two incident hinges; neither sensor is privileged.
        discrepancy=target-point(T,anchor_unknown)
        T[:3,3]+=discrepancy/2
        poses[name]=T; angles[name]=float(q)
        axis_error=T[:3,:3]@axis_unknown-axis_target
        diagnostics[name]={'position_residual_m':float(np.linalg.norm(discrepancy)/2),
            'axis_residual':float(np.linalg.norm(axis_error)), 'angular_information':float(amplitude),
            'determined':bool(amplitude>1e-10), 'xml_limit_violation_rad':violation}
    solve('rear_plate',SENSORS[0],SENSORS[0],SENSORS[1],SENSORS[1])
    solve('plate_mid3top',SENSORS[0],'plate_mid3top',SENSORS[2],SENSORS[2])
    solve('plate_mid3bottom',SENSORS[1],'plate_mid3bottom',SENSORS[3],SENSORS[3])
    solve('front_support',SENSORS[2],'front_support',SENSORS[3],'loop_front_closure',True)
    poses['loop_front_closure']=poses['front_support']@np.linalg.inv(g['closure_loop_to_front'])
    seam=[]
    initial=forward(g)
    for a in [[.008,0,.00025],[.012,0,.00025]]:
        bottom=point(np.linalg.inv(initial['plate_mid3bottom'])@initial['plate_mid3top'],a)
        seam.append(np.linalg.norm(point(poses['plate_mid3top'],a)-point(poses['plate_mid3bottom'],bottom)))
    diagnostics['waist_seam_max_m']=float(max(seam))
    P1=point(poses['rear_plate'],g['P1_rear_B_m']); P2=point(poses['plate_mid3top'],g['P2_midtop_B_m'])
    return poses,P1,P2,diagnostics,angles
