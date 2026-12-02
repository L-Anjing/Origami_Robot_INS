function validation=replay_public_navigation(folder)
% Fresh full-rate replay of the UNCHANGED A equations, not a new C filter.
% Reads gyro/force/time only; reuses the frozen original static calibration.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1,folder=fullfile(root,'results','single_cell_full_validation');end
if ~isfolder(folder),mkdir(folder);end
file=fullfile(root,'data','v2','imu_datav2.csv');
opts=detectImportOptions(file);selected={'time_s'};
for i=0:3
    selected=[selected,strcat(sprintf('imu%d_',i),{'gx_rad_s','gy_rad_s','gz_rad_s','ax_m_s2','ay_m_s2','az_m_s2'})];
end
opts.SelectedVariableNames=selected;d=readtable(file,opts);times=d.time_s;
manifest=jsondecode(fileread(fullfile(root,'results','single_cell_research_baseline','baseline_manifest.json')));
first=find(times>=manifest.navigation_start_s-1e-9,1);assert(all(diff(times)>0));
n=numel(times)-first+1;position=zeros(n,3);velocity=zeros(n,3);q=zeros(4,4);bg=zeros(4,3);ba=zeros(4,3);initial=zeros(4,3);
gyro=zeros(numel(times),3,4);force=gyro;
for i=1:4
    s=manifest.initial_imu_states(i);initial(i,:)=s.position_W_m(:)';q(i,:)=s.quaternion_WI_wxyz(:)';
    bg(i,:)=s.gyro_bias_estimate_rad_s(:)';ba(i,:)=s.accel_parallel_bias_estimate_m_s2(:)';
    prefix=sprintf('imu%d_',i-1);
    gyro(:,:,i)=d{:,strcat(prefix,{'gx_rad_s','gy_rad_s','gz_rad_s'})};
    force(:,:,i)=d{:,strcat(prefix,{'ax_m_s2','ay_m_s2','az_m_s2'})};
end
position(1,:)=mean(initial,1);previousPosition=position(1,:);previousVelocity=[0 0 0];
fprintf('Fresh A replay: %d original frames, %.3f to %.3f s; frozen original calibration.\n',n,times(first),times(end));
started=tic;
for k=first+1:numel(times)
    dt=times(k)-times(k-1);acceleration=zeros(1,3);
    for i=1:4
        omega=(.5*(gyro(k-1,:,i)+gyro(k,:,i))-bg(i,:))*dt;
        angle=norm(omega);scale=.5;if angle>=1e-12,scale=sin(angle/2)/angle;end
        dq=[cos(angle/2),scale*omega];u=q(i,2:4);v=dq(2:4);
        next=[q(i,1)*dq(1)-dot(u,v),q(i,1)*v+dq(1)*u+cross(u,v)];q(i,:)=next/norm(next);
        specific=.5*(force(k-1,:,i)+force(k,:,i))-ba(i,:);
        R=quatmat(q(i,:));acceleration=acceleration+.25*(specific*R'+[0 0 -9.81]);
    end
    previousPosition=previousPosition+previousVelocity*dt+.5*acceleration*dt^2;
    previousVelocity=previousVelocity+acceleration*dt;
    position(k-first+1,:)=previousPosition;velocity(k-first+1,:)=previousVelocity;
    if mod(k-first,20000)==0,fprintf('  replay %d / %d\n',k-first,n);drawnow;end
end
time_s=times(first:end);elapsed_s=toc(started);
old=readtable(fullfile(root,'results','single_cell_research_baseline','common_navigation.csv'));
sample_indices=round(interp1(time_s,(1:n)',old.time_s,'nearest'));
sample_times=time_s(sample_indices);sample_positions=position(sample_indices,:);sample_velocities=velocity(sample_indices,:);
assert(max(abs(sample_times-old.time_s))<1e-8,'Sample time mismatch.');
dp=vecnorm(sample_positions-old{:,{'px','py','pz'}},2,2);dv=vecnorm(sample_velocities-old{:,{'vx','vy','vz'}},2,2);
validation=struct('frames',n,'start_s',time_s(1),'end_s',time_s(end),'elapsed_s',elapsed_s, ...
    'max_position_difference_vs_original_A_m',max(dp),'max_velocity_difference_vs_original_A_m_s',max(dv), ...
    'scope','fresh full-rate A gyro-only public integration, frozen original static calibration; C is not rerun', ...
    'raw_columns','time, gyro, specific force only; no recorded positions/quaternions');
assert(max(dp)<1e-7&&max(dv)<1e-8,'Fresh A replay does not reproduce original A.');
save(fullfile(folder,'navigation_replay.mat'),'time_s','position','velocity','sample_times','sample_positions','sample_velocities','validation');
writetable(array2table([sample_times sample_positions sample_velocities], ...
    'VariableNames',{'time_s','px','py','pz','vx','vy','vz'}),fullfile(folder,'navigation_replay_samples.csv'));
fid=fopen(fullfile(folder,'navigation_replay_validation.json'),'w');fprintf(fid,'%s',jsonencode(validation,PrettyPrint=true));fclose(fid);disp(validation);
end
function R=quatmat(q)
v=q(2:4)';K=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];R=eye(3)+2*q(1)*K+2*K*K;
end
