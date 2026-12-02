"""Ideal four-IMU sites and synchronized sensor / world-position data export.

The raw inertial channels are native MuJoCo site sensors. framequat is exact
attitude ground truth (an ideal AHRS output), not an observable of a raw 6-axis
IMU alone. Geometry annotations and sites have no mass or collision effect.
"""
import csv
import copy
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import mujoco
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent/'slit_demo'))
from endplate_geometry import convex_hull_xy
from adaptive_model import FOLD_JOINTS

IMU_BODIES = ('plate_top_right2', 'plate_bottom_right2',
              'plate_top_right3', 'plate_bottom_right3')
PLATE_BODIES = ('rear_plate', 'plate_top_right2', 'plate_bottom_right2',
                'plate_mid3top', 'plate_mid3bottom',
                'plate_top_right3', 'plate_bottom_right3', 'front_support')

# User-selected centerline reference points, ordered from rear/left to front/right.
# Internal sites remain available for geometry; only these five are exported.
FIVE_POINT_SOURCES = ((0,6),(38,42),(16,17,21,22),(41,45),(34,35))
FIVE_POINT_NAMES = ('rear_outer_edge_midpoint','rear_fold_connection_midpoint',
                    'central_waist_midpoint','front_fold_connection_midpoint',
                    'front_outer_edge_midpoint')


def select_five_nodes(manifest):
    """Select the five pictured geometric midpoints without changing physics."""
    result = copy.deepcopy(manifest)
    if result.get('node_schema') == 'five_centerline_points':
        return result
    old = result['nodes']
    if len(old) != 58:
        raise ValueError('Expected the original 58-node geometry mapping')
    descriptions = ('Midpoint of the rear endboard outer transverse edge.',
                    'Midpoint of the two rear orange/blue fold anchors.',
                    'Mean of the four corner nodes on the two central waist narrow edges.',
                    'Midpoint of the two front orange/blue fold anchors.',
                    'Midpoint of the front endboard outer transverse edge.')
    points=[]
    for i, indices in enumerate(FIVE_POINT_SOURCES):
        components=[]
        for source_id in indices:
            component=copy.deepcopy(old[source_id])
            component.update(source_node_id=source_id,weight=1./len(indices))
            components.append(component)
        points.append(dict(id=i,label='P'+str(i),name=FIVE_POINT_NAMES[i],
                           kind='centerline_vertex',definition=descriptions[i],components=components))
    result.update(schema_version=2,node_schema='five_centerline_points',nodes=points,
                  node_note='Only five requested centerline reference points P0..P4 are exported. Each is the explicitly weighted world-space midpoint of its component material sites; it is not a separate rigid body or an IMU measurement.')
    for plate in result['plates']:
        if 'vertex_node_ids' in plate:
            plate['source_vertex_ids_58'] = plate.pop('vertex_node_ids')
    return result


def read_node_positions(model,data,manifest):
    """Read material-site positions or weighted geometric reference points."""
    return np.asarray([sum((float(c['weight'])*data.site_xpos[model.site(c['site']).id]
                            for c in node['components']),np.zeros(3)) if 'components' in node
                       else data.site_xpos[model.site(node['site']).id].copy()
                       for node in manifest['nodes']])


def _numbers(values):
    return ' '.join('{:.12g}'.format(float(x)) for x in np.asarray(values).ravel())


def _polygon_geometry(vertices):
    """CCW local-XY midplane outline and area centroid of an extruded plate."""
    vertices = np.asarray(vertices, dtype=float)
    outline = convex_hull_xy(vertices[:, :2])
    following = np.roll(outline, -1, axis=0)
    cross = outline[:, 0]*following[:, 1]-following[:, 0]*outline[:, 1]
    area = .5*np.sum(cross)
    center_xy = np.sum((outline+following)*cross[:, None], axis=0)/(6*area)
    z = (vertices[:, 2].min()+vertices[:, 2].max())/2
    return np.column_stack((outline, np.full(len(outline), z))), np.r_[center_xy, z]


def instrument_xml(root):
    """Append sites/sensors to an XML Element; return a JSON-ready manifest."""
    if root.find(".//site[@name='imu_0']") is not None:
        raise ValueError('Model is already instrumented')
    bodies = {b.attrib['name']: b for b in root.findall('.//body')}
    meshes = {m.attrib['name']: m for m in root.findall('asset/mesh')}
    # Compile the untouched flat model to resolve all nested body rotations.
    flat_model = mujoco.MjModel.from_xml_string(ET.tostring(root, encoding='unicode'))
    flat_data = mujoco.MjData(flat_model)
    mujoco.mj_forward(flat_model, flat_data)
    sensor = root.find('sensor')
    if sensor is None:
        sensor = ET.SubElement(root, 'sensor')
    manifest = {
        'schema_version': 1,
        'world_frame': 'Right-handed: +X forward, +Y left, +Z up; ground Z=0; metres.',
        'imu_frame': 'Each IMU is rigidly attached to its panel. Its axes equal world axes in the nominal flat design pose.',
        'placement': 'Panel polygon area centroid in the thickness midplane; ideal embedded massless sensor, no package thickness.',
        'quaternion_convention': 'wxyz, active rotation IMU-local vectors into world: v_W = R(q_WI) v_I; continuous sign per IMU.',
        'acceleration_convention': 'Native site accelerometer specific force f_I=R_WI.T@(a_W-g_W), m/s^2; stationary horizontal sensor reads [0,0,+9.81].',
        'gyro_convention': 'Native site gyroscope angular velocity of IMU relative to world, expressed in IMU-local axes; rad/s.',
        'attitude_source': 'Exact framequat ground truth, representing ideal AHRS attitude; raw accelerometer/gyroscope alone do not measure an absolute quaternion.',
        'noise': 'Ideal noiseless and bias-free sensors; no invented sensor noise, bandwidth or saturation specification.',
        'position_source': 'MuJoCo world-position ground truth labels; not directly measured by an IMU.',
        'node_note': 'Plate corners are thickness-midplane material nodes, not every triangle vertex. Different bodies may have separate IDs at a shared crease; no averaging hides closure errors.',
        'imus': [], 'nodes': [], 'plates': [],
    }

    def node(body, position, name, kind, **details):
        index = len(manifest['nodes'])
        site_name = 'node_{:03d}'.format(index)
        ET.SubElement(bodies[body], 'site', name=site_name, pos=_numbers(position),
                      type='sphere', size='.00015', rgba='0 0 0 0', group='5')
        item = dict(id=index, name=name, body=body, site=site_name,
                    position_body_m=np.asarray(position).tolist(), kind=kind)
        item.update(details)
        manifest['nodes'].append(item)
        return index

    centers = {}
    for body_name in PLATE_BODIES:
        geom = bodies[body_name].find("geom[@type='mesh']")
        if geom is None:
            raise ValueError('Missing structural plate mesh: '+body_name)
        mesh = meshes[geom.attrib['mesh']]
        vertices = np.fromstring(mesh.attrib['vertex'], sep=' ').reshape(-1, 3)
        if geom.attrib.get('pos', '0 0 0') != '0 0 0' or 'quat' in geom.attrib:
            raise ValueError('Expected body-local embedded mesh; transform handling required')
        outline, center = _polygon_geometry(vertices)
        centers[body_name] = center
        ids = [node(body_name, point, body_name+'_corner_'+str(i), 'plate_vertex',
                    plate_vertex_index=i) for i, point in enumerate(outline)]
        manifest['plates'].append(dict(body=body_name, vertex_node_ids=ids,
                                       outline_body_m=outline.tolist(), area_centroid_body_m=center.tolist(),
                                       rgba=[float(x) for x in geom.attrib.get('rgba', '.5 .5 .5 1').split()]))
    for joint_name in FOLD_JOINTS:
        owners = [b for b in bodies.values() if b.find("joint[@name='"+joint_name+"']") is not None]
        if len(owners) != 1:
            raise ValueError('Missing or duplicate fold joint '+joint_name)
        body = owners[0]
        joint = body.find("joint[@name='"+joint_name+"']")
        node(body.attrib['name'], np.fromstring(joint.attrib.get('pos', '0 0 0'), sep=' '),
             joint_name+'_anchor', 'fold_anchor', joint=joint_name)
    for end in ('rear', 'front'):
        for i in range(2):
            for j in range(2):
                body_name = '{}_leg_{}_{}'.format(end, i, j)
                geom = bodies[body_name].find("geom[@name='"+body_name+"_tip']")
                node(body_name, np.fromstring(geom.attrib['pos'], sep=' '),
                     body_name+'_tip_center', 'foot_tip')
    colors = ('1 .25 .25 1', '.2 1 .4 1', '.3 .55 1 1', '1 .3 1 1')
    for index, body_name in enumerate(IMU_BODIES):
        q = flat_data.xquat[flat_model.body(body_name).id].copy()
        q[1:] *= -1  # R_body^T: flat nominal site axes coincide with world axes.
        q[np.abs(q)<1e-14] = 0
        site_name = 'imu_'+str(index)
        ET.SubElement(bodies[body_name], 'site', name=site_name,
                      pos=_numbers(centers[body_name]), quat=_numbers(q),
                      type='sphere', size='.0010', rgba=colors[index], group='0')
        names = {key: site_name+'_'+key for key in ('quat', 'gyro', 'acc')}
        ET.SubElement(sensor, 'framequat', name=names['quat'], objtype='site', objname=site_name)
        ET.SubElement(sensor, 'gyro', name=names['gyro'], site=site_name)
        ET.SubElement(sensor, 'accelerometer', name=names['acc'], site=site_name)
        manifest['imus'].append(dict(id=index, body=body_name, site=site_name,
                                    position_body_m=centers[body_name].tolist(),
                                    quaternion_body_wxyz=q.tolist(), sensors=names))
        node(body_name, centers[body_name], site_name+'_center', 'imu_center', imu_id=index)
    crack_points = []
    crack_names = []
    for name in ('wide_roof', 'narrow_roof'):
        geom = root.find("worldbody/geom[@name='"+name+"']")
        if geom is None:
            raise ValueError('Expected roof '+name)
        pos, half = [np.fromstring(geom.attrib[key], sep=' ') for key in ('pos','size')]
        for label, sx, sy in (('entry_right',-1,-1),('entry_left',-1,1),
                              ('exit_left',1,1),('exit_right',1,-1)):
            crack_points.append((pos+half*np.array([sx,sy,-1])).tolist())
            crack_names.append(name+'_'+label+'_underside')
    manifest['crack_points_world_m'] = crack_points
    manifest['crack_point_names'] = crack_names
    return select_five_nodes(manifest)


def _read_imu(model, data, manifest, previous_q=None):
    quat, gyro, acc, pos = [], [], [], []
    for item in manifest['imus']:
        values = {}
        for key, name in item['sensors'].items():
            sensor = model.sensor(name)
            start, count = int(sensor.adr[0]), int(sensor.dim[0])
            values[key] = data.sensordata[start:start+count].copy()
        q = values['quat']
        if previous_q is not None and np.dot(q, previous_q[item['id']]) < 0:
            q *= -1
        quat.append(q)
        gyro.append(values['gyro'])
        acc.append(values['acc'])
        pos.append(data.site_xpos[model.site(item['site']).id].copy())
    return tuple(np.asarray(v) for v in (quat, gyro, acc, pos))


def save_initial(model, data, manifest, output):
    """Persist known initial generalized and sensor poses before recorded motion."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    q, gyro, acc, pos = _read_imu(model, data, manifest)
    root_id = model.body('rear_plate').id
    initial = {'time_s':float(data.time), 'qpos':data.qpos.tolist(), 'qvel':data.qvel.tolist(),
               'root_position_world_m':data.xpos[root_id].tolist(),
               'root_quaternion_world_wxyz':data.xquat[root_id].tolist(),
               'imu_quaternions_WI_wxyz':q.tolist(), 'imu_positions_world_m':pos.tolist(),
               'imu_gyro_local_rad_s':gyro.tolist(), 'imu_acc_local_m_s2':acc.tolist(),
               'imus':[], 'nodes':[],
               'generalized_coordinates':[],
               'coordinate_conventions':{k:manifest[k] for k in ('world_frame','imu_frame','quaternion_convention','acceleration_convention','gyro_convention')}}
    for item, qi, pi in zip(manifest['imus'], q, pos):
        record = dict(item)
        record.update(position_world_m=pi.tolist(), quaternion_world_wxyz=qi.tolist())
        initial['imus'].append(record)
    for item, point in zip(manifest['nodes'],read_node_positions(model,data,manifest)):
        record = dict(item)
        record['position_world_m'] = point.tolist()
        initial['nodes'].append(record)
    for jid in range(model.njnt):
        initial['generalized_coordinates'].append({'name':mujoco.mj_id2name(model,mujoco.mjtObj.mjOBJ_JOINT,jid),
           'type':int(model.jnt_type[jid]),'qpos_address':int(model.jnt_qposadr[jid]),'qvel_address':int(model.jnt_dofadr[jid])})
    (output/'initial_state.json').write_text(json.dumps(initial,indent=2)+'\n',encoding='utf-8')
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    return initial


class Recorder:
    """Stream compatible TXT/CSV and collect synchronized, full precision NPZ."""
    def __init__(self, model, output, manifest, dt=.001):
        self.model, self.output, self.manifest, self.dt = model, Path(output), manifest, float(dt)
        self.output.mkdir(parents=True,exist_ok=True)
        self.manifest.update(sample_interval_s=self.dt, sample_rate_hz=1/self.dt,
                             physics_timestep_s=float(model.opt.timestep),
                             legacy_format='step id qw qx qy qz wx wy wz ax ay az; (4 IMU blocks); 9 controls; V node XYZ by ID; C eight fixed roof-corner XYZ. No header; same semicolon layout as original mocap script, increased precision.',
                             legacy_step='Sample index round(time/sample_interval), incrementing by 1. At default 1 kHz, the old reader time=first_field/1000 remains valid. CSV/NPZ separately store actual physics_step.',
                             control_columns=[{'name':mujoco.mj_id2name(model,mujoco.mjtObj.mjOBJ_ACTUATOR,i),
                                               'unit':'rad/s' if i==0 else 'rad'} for i in range(model.nu)])
        self.node_count = len(manifest['nodes'])
        self.qprev = None
        self.closed = False
        self.columns = ('time','sample_index','physics_step','stage','q','gyro','acc','imu_pos','node_pos','ctrl','qpos','qvel')
        self.arrays = {key:[] for key in self.columns}
        self.files = [self.output/name for name in ('quaternion_data_L.txt','imu_data.csv','node_positions.csv')]
        self.handles = [p.open('w',encoding='utf-8',newline='') for p in self.files]
        self.legacy, imu_handle, node_handle = self.handles
        self.imu_writer, self.node_writer = csv.writer(imu_handle), csv.writer(node_handle)
        imu_header = ['time_s','physics_step','stage']
        for i in range(4):
            imu_header += ['imu{}_{}'.format(i,s) for s in ('qw','qx','qy','qz','gx_rad_s','gy_rad_s','gz_rad_s',
                                                           'ax_m_s2','ay_m_s2','az_m_s2','px_world_m','py_world_m','pz_world_m')]
        node_header = ['time_s','physics_step'] + ['node{:03d}_{}_world_m'.format(i,a)
                            for i in range(self.node_count) for a in ('x','y','z')]
        self.imu_writer.writerow(imu_header)
        self.node_writer.writerow(node_header)
        self.crack_segment = 'C '+_numbers(manifest['crack_points_world_m'])
        (self.output/'manifest.json').write_text(json.dumps(self.manifest,indent=2)+'\n',encoding='utf-8')

    def sample(self, data, stage):
        if self.closed:
            raise RuntimeError('Recorder already closed')
        t = float(data.time)
        if self.arrays['time'] and t <= self.arrays['time'][-1]:
            raise ValueError('Samples must have strictly increasing timestamps')
        step = int(round(t/self.model.opt.timestep))
        sample_index = int(round(t/self.dt))
        q, gyro, acc, pos = _read_imu(self.model,data,self.manifest,self.qprev)
        self.qprev = q
        nodes = read_node_positions(self.model,data,self.manifest)
        values = (t,sample_index,step,int(stage),q,gyro,acc,pos,nodes,data.ctrl.copy(),data.qpos.copy(),data.qvel.copy())
        for key, value in zip(self.columns, values):
            self.arrays[key].append(value)
        imu_blocks = [str(i)+' '+_numbers(np.r_[q[i],gyro[i],acc[i]]) for i in range(4)]
        self.legacy.write(str(sample_index)+' '+';'.join(imu_blocks)+'; '+_numbers(data.ctrl)+
                          '; V '+_numbers(nodes)+'; '+self.crack_segment+'\n')
        self.imu_writer.writerow([format(t,'.12g'),step,int(stage)]+
                                ['{:.12g}'.format(float(v)) for i in range(4) for v in np.r_[q[i],gyro[i],acc[i],pos[i]]])
        self.node_writer.writerow([format(t,'.12g'),step]+['{:.12g}'.format(float(v)) for v in nodes.ravel()])

    def close(self):
        if self.closed:
            return
        for handle in self.handles:
            handle.close()
        arrays = {key:np.asarray(values,dtype=np.int64 if key in ('sample_index','physics_step','stage') else np.float64)
                  for key,values in self.arrays.items()}
        np.savez_compressed(self.output/'dataset.npz',**arrays)
        self.manifest['sample_count'] = len(arrays['time'])
        self.manifest['array_shapes'] = {key:list(value.shape) for key,value in arrays.items()}
        self.manifest['npz_arrays'] = {
            'time':'recorded seconds', 'sample_index':'integer sample index matching legacy first field', 'physics_step':'integer physics step', 'stage':'controller stage index',
            'q':'[N,4,4] wxyz IMU-to-world attitude', 'gyro':'[N,4,3] local rad/s',
            'acc':'[N,4,3] local specific force m/s^2', 'imu_pos':'[N,4,3] world m',
            'node_pos':'[N,node_count,3] world m; IDs in manifest', 'ctrl':'[N,9] rotor rad/s then 8 fold targets rad',
            'qpos':'[N,nq] generalized-coordinate truth, for exact geometry replay',
            'qvel':'[N,nv] generalized-velocity truth, for independent sensor recomputation'}
        (self.output/'manifest.json').write_text(json.dumps(self.manifest,indent=2)+'\n',encoding='utf-8')
        self.closed = True
        return self.manifest
