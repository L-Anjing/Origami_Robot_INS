function export_shape_animation(folder)
% Export actual MATLAB reconstruction, all frames, 3x playback in an MP4.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1,folder=fullfile(root,'outputs','shape_animation');end
if ~isfolder(folder),mkdir(folder);end
d=load(fullfile(root,'results','single_cell_shape_fix','matlab_solver','shape_output.mat'));
g=d.g;names={'rear_plate','plate_top_right2','plate_bottom_right2','plate_mid3top','plate_mid3bottom','plate_top_right3','plate_bottom_right3','front_support'};
fig=figure('Color','w','Position',[80 80 1280 720],'MenuBar','none','ToolBar','none','Name','MATLAB constrained shape export');
cleanup=onCleanup(@()close(fig));
axesList=gobjects(2,1);patches=gobjects(8,2);imu=gobjects(2,1);labels=gobjects(4,2);
for panel=1:2
    ax=axes(fig,'Position',[.035+(panel-1)*.49 .21 .455 .65]);axesList(panel)=ax;hold(ax,'on');grid(ax,'on');axis(ax,'equal');
    for i=1:8
        b=g.bodies.(names{i});patches(i,panel)=patch(ax,'Vertices',b.mesh.vertices,'Faces',b.mesh.faces+1, ...
            'FaceColor',b.color(:)','FaceAlpha',.95,'EdgeColor',[.25 .3 .35],'LineWidth',.6);
    end
    imu(panel)=scatter3(ax,nan,nan,nan,30,[.1 .2 .35],'filled');
    for i=1:4,labels(i,panel)=text(ax,0,0,0,sprintf(' IMU%d',i-1),'FontSize',10);end
    xlim(ax,[-55 160]);ylim(ax,[-50 50]);zlim(ax,[-50 50]);
    xlabel(ax,'X relative to P1 [mm]');ylabel(ax,'Y [mm]');zlabel(ax,'Z [mm]');
    set(ax,'FontName','Arial','FontSize',11);
    if panel==1,view(ax,35,24);title(ax,'3D reconstruction');else,view(ax,0,0);title(ax,'XZ side view');end
end
annotation(fig,'textbox',[.035 .9 .93 .08],'String','Closed-loop kinematic shape reconstruction', ...
    'EdgeColor','none','FontName','Arial','FontSize',23,'Color',[.15 .15 .15]);
status=annotation(fig,'textbox',[.035 .065 .93 .08],'String','','EdgeColor','none','FontName','Arial','FontSize',15);
annotation(fig,'textbox',[.035 .015 .93 .045],'String','Estimated IMU poses and unchanged robot geometry. P1-centred view in mm. 3x playback.', ...
    'EdgeColor','none','FontName','Arial','FontSize',12,'Color',[.4 .4 .4]);
writer=VideoWriter(fullfile(folder,'constrained_shape_matlab_3x.mp4'),'MPEG-4');writer.FrameRate=30;writer.Quality=92;open(writer);
videoCleanup=onCleanup(@()close(writer));
[~,posterIndex]=min(abs(d.times-36.9));
for k=1:numel(d.times)
    T=struct();for j=1:numel(d.names),T.(d.names{j})=reshape(d.poses(k,j,:),4,4);end
    P1=pt(T.rear_plate,g.P1_rear_B_m);centers=zeros(4,3);
    for j=1:4,centers(j,:)=(pt(T.(g.sensors(j).body),g.sensors(j).center_B_m)-P1)'*1000;end
    for panel=1:2
        for j=1:8
            b=g.bodies.(names{j});H=T.(names{j});vertices=(b.mesh.vertices*H(1:3,1:3)'+H(1:3,4)'-P1')*1000;
            set(patches(j,panel),'Vertices',vertices);
        end
        set(imu(panel),'XData',centers(:,1),'YData',centers(:,2),'ZData',centers(:,3));
        for j=1:4,set(labels(j,panel),'Position',centers(j,:));end
    end
    set(status,'String',sprintf('Recorded time %.3f s     Waist closure %.3f mm     Front soft-connection residual %.3f mm',d.times(k),1000*d.stats(k,7),1000*d.stats(k,8)));
    drawnow;frame=getframe(fig);writeVideo(writer,frame);
    if k==posterIndex,imwrite(frame.cdata,fullfile(folder,'constrained_shape_poster.png'));end
    if mod(k,200)==0,fprintf('MATLAB video %d / %d\n',k,numel(d.times));end
end
clear videoCleanup cleanup
disp('MATLAB_SHAPE_VIDEO_EXPORT_OK');
end
function p=pt(T,a),p=T(1:3,1:3)*a(:)+T(1:3,4);end
