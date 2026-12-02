function r = load_single_cell_recording(imuFile, nodeFile)
% Diagnostic reference from recorded poses, WITHOUT INS propagation/filtering.
% r=load_single_cell_recording; animate_single_cell_shape(r,[]);
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1 || isempty(imuFile),imuFile=fullfile(root,'data','v2','imu_datav2.csv');end
if nargin<2 || isempty(nodeFile),nodeFile=fullfile(root,'data','v2','node_positions.csv');end
r.geometry=jsondecode(fileread(fullfile(root,'config','single_cell_geometry.json')));
% Diagnose the original model limits without clipping recorded hinge angles.
r.geometry.kinematic_reconstruction.enforce_xml_joint_limits=false;
fprintf('Reading recorded IMU and node CSV files...\n');drawnow;
d=readtable(imuFile); nodes=readtable(nodeFile);
assert(height(d)==height(nodes) && all(abs(d.time_s-nodes.time_s)<1e-9), ...
    'single_cell:Sync','IMU and node timestamps must match exactly.');
assert(all(isfinite(d.time_s)) && all(diff(d.time_s)>0),'single_cell:Time','Invalid timestamps.');
% Display at 50 Hz; use original synchronized records without interpolation.
indices=unique([1:20:height(d),height(d)]);d=d(indices,:);nodes=nodes(indices,:);
r.times=d.time_s;r.defaultMode='recorded';r.folder=fileparts(imuFile);
parts=cell(4,1);
for i=0:3
    prefix=sprintf('imu%d_',i);
    values=[d{:,strcat(prefix,{'px_world_m','py_world_m','pz_world_m'})}, ...
        d{:,strcat(prefix,{'qw','qx','qy','qz'})}];
    assert(all(isfinite(values),'all') && all(abs(vecnorm(values(:,4:7),2,2)-1)<1e-3), ...
        'single_cell:Pose','Invalid recorded positions or quaternion norms.');
    parts{i+1}=array2table([d.time_s,repmat(i,height(d),1),values], ...
        'VariableNames',{'time_s','imu','px','py','pz','qw','qx','qy','qz'});
    parts{i+1}.mode=repmat("recorded",height(d),1);
end
r.imu=vertcat(parts{:});r.recordedNodes=nodes;
r.navigation=table(d.time_s,repmat("recorded",height(d),1), ...
    nodes.node001_x_world_m,nodes.node001_y_world_m,nodes.node001_z_world_m, ...
    'VariableNames',{'time_s','mode','truth_p1_x','truth_p1_y','truth_p1_z'});
% Compute the reference P1 from recorded IMU poses, independently of node001.
p1=zeros(height(d),3); previous=struct();residuals=zeros(height(d),3);
fprintf('Reconstructing %d display frames; this may take a few minutes...\n',height(d));drawnow;
for k=1:height(d)
    rows=r.imu(abs(r.imu.time_s-d.time_s(k))<1e-9,:);
    shape=single_cell_recover_shape(r.geometry,rows,previous);
    p1(k,:)=shape.P1';previous=shape.angles;
    residuals(k,:)=[shape.seamResidual,shape.maxHingeResidual, ...
        max(structfun(@(s)s.xml_limit_violation_rad,shape.diagnostics))];
    if mod(k,1000)==0,fprintf('  %d / %d frames\n',k,height(d));drawnow;end
end
r.navigation.p1_x=p1(:,1);r.navigation.p1_y=p1(:,2);r.navigation.p1_z=p1(:,3);
r.recordingDiagnostics=table(d.time_s, ...
    vecnorm(p1-r.navigation{:,{'truth_p1_x','truth_p1_y','truth_p1_z'}},2,2), ...
    residuals(:,1),residuals(:,2),residuals(:,3), ...
    'VariableNames',{'time_s','p1_node_error_m','seam_residual_m','hinge_residual_m','joint_limit_violation_rad'});
disp('Recorded-pose diagnostic maxima (50 Hz display samples):');
disp(varfun(@max,r.recordingDiagnostics(:,2:end)));
end
