function summary=run_kinematic_shape(varargin)
%RUN_KINEMATIC_SHAPE Base MATLAB offline production shape optimization.
% Uses ONLY original A+C estimates, XML topology and installed extrinsics.
% run_kinematic_shape; animate_shape_fix('Speed',3);
p=inputParser;addParameter(p,'MaxFrames',Inf);addParameter(p,'OutputFolder','');parse(p,varargin{:});
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'results','single_cell_shape_fix','matlab_solver');
if isfinite(p.Results.MaxFrames),folder=fullfile(root,'outputs','shape_fix_smoke');end
if ~isempty(p.Results.OutputFolder),folder=p.Results.OutputFolder;end
if ~isfolder(folder),mkdir(folder);end
g=load_shape_model();
% Production deliberately reads ONLY estimated states, not navigation.csv
% (the general plotting loader also reads evaluation truth columns).
r=struct();r.imu=readtable(fullfile(root,'results','single_cell_research_baseline','imu_states.csv'),'TextType','string');
r.imu=r.imu(r.imu.mode=="C",:);r.times=unique(r.imu.time_s);
times=r.times(1:min(numel(r.times),p.Results.MaxFrames));
names=fieldnames(g.bodies);N=numel(times);previous=[];poses=nan(N,numel(names),16);angles=zeros(N,8);physicalAngles=zeros(N,8);stats=zeros(N,9);imuOutput=zeros(N,4,7);
fprintf('MATLAB shape optimizer: %d frames, public INS unchanged.\n',N);
for k=1:N
    rows=sortrows(r.imu(abs(r.imu.time_s-times(k))<1e-7 & r.imu.mode=="C",:),'imu');
    pos=rows{:,{'px','py','pz'}};R=zeros(3,3,4);
    for i=1:4,R(:,:,i)=quatmat(rows{i,{'qw','qx','qy','qz'}});end
    dt=.1;if k>1,dt=times(k)-times(k-1);end
    s=KinematicShapeEstimator(g,pos,R,previous,dt);previous=s;
    angles(k,:)=s.angles;physicalAngles(k,:)=s.physicalAngles;stats(k,:)=[s.success,s.iterations,s.nfev,s.cost,s.duration_s,s.centroidChange_m,max(vecnorm(s.connectResiduals)),norm(s.weldResidual(1:3)),max(s.xmlLimitViolation)];
    for j=1:numel(names),poses(k,j,:)=s.poses.(names{j})(:);end
    for j=1:4,imuOutput(k,j,:)=[s.positions(j,:) rotquat(s.rotations(:,:,j))];end
    if mod(k,50)==0||k==1,fprintf('  %d / %d | cost %.4f | success %d\n',k,N,s.cost,s.success);drawnow;end
end
% Write after completion, so a partial run cannot look like full playback data.
fid=fopen(fullfile(folder,'shape_estimates.csv'),'w');cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'time_s,mode,body,px,py,pz,qw,qx,qy,qz\n');
for k=1:N
    for j=1:numel(names)
        T=reshape(poses(k,j,:),4,4);q=rotquat(T(1:3,1:3));
        fprintf(fid,'%.12g,AC_KinematicShape,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n',times(k),names{j},T(1:3,4),q);
    end
end
clear cleanup
statTable=array2table([times(:) stats],'VariableNames',{'time_s','success','iterations','nfev','cost','duration_s','centroid_change_m','seam_max_m','weld_position_m','xml_limit_violation_rad'});
writetable(statTable,fullfile(folder,'optimization_stats.csv'));
jointTable=array2table([times(:) physicalAngles],'VariableNames',[{'time_s'} s.jointNames]);writetable(jointTable,fullfile(folder,'joint_angles.csv'));
parameterNames=s.jointNames;parameterNames{strcmp(parameterNames,'plate_bottom_right2')}='waist_seam_hinge';
writetable(array2table([times(:) angles],'VariableNames',[{'time_s'} parameterNames]),fullfile(folder,'configuration_parameters.csv'));
save(fullfile(folder,'shape_output.mat'),'times','poses','angles','physicalAngles','imuOutput','names','stats','g','parameterNames');
summary=struct('frames',N,'failure_rate',mean(stats(:,1)==0),'mean_s',mean(stats(:,5)), ...
    'worst_s',max(stats(:,5)),'max_centroid_change_m',max(stats(:,6)), ...
    'solver','base MATLAB LM, waist spanning tree; rear lower hinge and front weld compliant','no_truth_feedback',true);
workspaceInfo=whos;summary.stored_workspace_bytes=sum([workspaceInfo.bytes]);
try
    memoryInfo=memory;summary.matlab_process_memory_bytes=memoryInfo.MemUsedMATLAB;
catch
    summary.matlab_process_memory_bytes=[];
end
summary.memory_scope='workspace snapshot and total MATLAB process; not MCU stack or isolated peak solver memory';
fid=fopen(fullfile(folder,'summary.json'),'w');fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true));fclose(fid);disp(summary);
end
function R=quatmat(q)
q=q/norm(q);v=q(2:4)';K=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];R=eye(3)+2*q(1)*K+2*K*K;
end
function q=rotquat(R)
K=[R(1,1)-R(2,2)-R(3,3),R(2,1)+R(1,2),R(3,1)+R(1,3),R(3,2)-R(2,3); ...
R(2,1)+R(1,2),R(2,2)-R(1,1)-R(3,3),R(3,2)+R(2,3),R(1,3)-R(3,1); ...
R(3,1)+R(1,3),R(3,2)+R(2,3),R(3,3)-R(1,1)-R(2,2),R(2,1)-R(1,2); ...
R(3,2)-R(2,3),R(1,3)-R(3,1),R(2,1)-R(1,2),trace(R)]/3;
[V,D]=eig(K);[~,i]=max(diag(D));q=V([4 1 2 3],i)';if q(1)<0,q=-q;end
end
