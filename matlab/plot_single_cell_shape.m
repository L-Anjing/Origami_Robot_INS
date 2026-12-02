function [shape, handles] = plot_single_cell_shape(results, time, mode, varargin)
% Example: r=load_single_cell_results; plot_single_cell_shape(r,66.123,[],'View','xz');
if nargin<1 || isempty(results), results=load_single_cell_results(); end
if ischar(results) || isstring(results), results=load_single_cell_results(results); end
if nargin<2 || isempty(time), time=results.times(1); end
if nargin<3 || isempty(mode), mode=results.defaultMode; end
p=inputParser;addParameter(p,'View','3d');addParameter(p,'Axes',[]);addParameter(p,'ShowTruth',false);addParameter(p,'Previous',struct());parse(p,varargin{:});
ax=p.Results.Axes;if isempty(ax),figure('Color','w');ax=axes();end
[~,k]=min(abs(results.times-time));time=results.times(k);
rows=results.imu(results.imu.mode==string(mode) & abs(results.imu.time_s-time)<1e-7,:);
shape=single_cell_recover_shape(results.geometry,rows,p.Results.Previous);
g=results.geometry;cla(ax);hold(ax,'on');handles.plates=gobjects(8,1);
names={'rear_plate','plate_top_right2','plate_bottom_right2','plate_mid3top','plate_mid3bottom','plate_top_right3','plate_bottom_right3','front_support'};
for i=1:numel(names)
    b=g.bodies.(names{i});T=shape.poses.(names{i});vertices=b.mesh.vertices*T(1:3,1:3)'+T(1:3,4)';
    handles.plates(i)=patch(ax,'Vertices',vertices,'Faces',b.mesh.faces+1,'FaceColor',b.color(:)',...
        'EdgeColor',[.25 .3 .35],'FaceAlpha',.8,'DisplayName',strrep(names{i},'_',' '));
end
handles.imu=scatter3(ax,shape.imu(:,1),shape.imu(:,2),shape.imu(:,3),45,[.1 .25 .4],'filled','DisplayName','IMU centers');
for i=1:4,text(ax,shape.imu(i,1),shape.imu(i,2),shape.imu(i,3),sprintf(' IMU%d',i-1));end
points=[shape.P1';shape.pivots(1,:);shape.P2';shape.pivots(3,:)];labels={'P1','P1''','P2','P3'''};
scatter3(ax,points(:,1),points(:,2),points(:,3),40,[.8 .1 .2],'filled');
for i=1:4,text(ax,points(i,1),points(i,2),points(i,3),[' ' labels{i}],'Color',[.7 .05 .1]);end
nav=results.navigation(results.navigation.mode==string(mode) & results.navigation.time_s<=time,:);
plot3(ax,nav.p1_x,nav.p1_y,nav.p1_z,'Color',[.7 .1 .2],'LineWidth',1,'DisplayName','P1 trajectory');
if p.Results.ShowTruth
    plot3(ax,nav.truth_p1_x,nav.truth_p1_y,nav.truth_p1_z,'k--','DisplayName','Recorded P1 (evaluation)');
end
if isfield(results,'recordedNodes')
    [~,nodeIndex]=min(abs(results.recordedNodes.time_s-time));
    nodeRow=results.recordedNodes(nodeIndex,:);xyz=zeros(5,3);
    for j=0:4
        xyz(j+1,:)=nodeRow{1,strcat(sprintf('node%03d_',j),{'x_world_m','y_world_m','z_world_m'})};
    end
    plot3(ax,xyz(:,1),xyz(:,2),xyz(:,3),'ko--','DisplayName','Recorded nodes (evaluation)');
end
axis(ax,'equal');grid(ax,'on');xlabel(ax,'X [m]');ylabel(ax,'Y [m]');zlabel(ax,'Z [m]');
switch lower(p.Results.View)
    case 'xy',view(ax,2);
    case 'xz',view(ax,0,0);
    otherwise,view(ax,35,25);
end
status='';if strcmp(mode,'C'),status=' | relative-only research baseline';end
if ~shape.determined,status=[status ' | unresolved hinge rotation'];end
if max(shape.seamResidual,shape.maxHingeResidual)>.001,status=[status ' | geometry mismatch'];end
% Tight local limits keep robot folding visible even with large navigation drift.
allp=shape.imu; center=mean(allp,1);xlim(ax,center(1)+[-.12 .12]);ylim(ax,center(2)+[-.07 .07]);zlim(ax,center(3)+[-.07 .07]);
title(ax,sprintf('%s t=%.3f s | seam %.2f mm | hinge %.2f mm%s',mode,time,shape.seamResidual*1000,shape.maxHingeResidual*1000,status));
hold(ax,'off');
end
