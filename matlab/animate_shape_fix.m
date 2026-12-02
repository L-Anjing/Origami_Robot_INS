function fig=animate_shape_fix(varargin)
%ANIMATE_SHAPE_FIX Same-scale G0/G3/optimized animation, base MATLAB only.
% animate_shape_fix('Speed',3,'View','xz');
% animate_shape_fix('Modes',{'G0','G1','G2','G3','AC_KinematicShape'});
% animate_shape_fix('Time',66.123,'MaxFrames',1);  % nearest exported frame
% G0/G1/G2 are ORACLE diagnostics; optimized mode contains NO recorded feedback.
p=inputParser;
addParameter(p,'Speed',3,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0);
addParameter(p,'View','3d',@(x)any(strcmpi(x,{'3d','xz','xy'})));
addParameter(p,'Frame','P1',@(x)any(strcmpi(x,{'P1','world','rear'})));
addParameter(p,'Modes',{'G0','G3','AC_KinematicShape'});
addParameter(p,'Time',5);addParameter(p,'Stride',1,@(x)x>=1&&x==floor(x));
addParameter(p,'MaxFrames',Inf);addParameter(p,'Visible','on');parse(p,varargin{:});opt=p.Results;
root=fileparts(fileparts(mfilename('fullpath')));folder=fullfile(root,'results','single_cell_shape_fix');
persistent data signature
files={fullfile(folder,'diagnostic_poses.csv'),fullfile(folder,'shape_estimates.csv')};
nativeFile=fullfile(folder,'matlab_solver','shape_estimates.csv');
if isfile(nativeFile),files{2}=nativeFile;end
info=[dir(files{1});dir(files{2})];stamp=[info.datenum info.bytes];
if isempty(data)||~isequal(signature,stamp)
    fprintf('Loading shape comparison; normal optimized mode does not use diagnostic poses in its solver.\n');drawnow;
    a=readtable(files{1},'TextType','string');b=readtable(files{2},'TextType','string');d=[a;b];
    data=struct();data.times=unique(d.time_s);data.names=fieldnames(jsondecode(fileread(fullfile(folder,'geometry_config.json'))).bodies);
    modes=unique(d.mode);
    for i=1:numel(modes)
        for j=1:numel(data.names)
            rows=sortrows(d(d.mode==modes(i)&d.body==string(data.names{j}),:),'time_s');
            assert(height(rows)==numel(data.times),'Missing synchronized pose rows.');
            data.(char(modes(i))).(data.names{j})=rows{:,{'px','py','pz','qw','qx','qy','qz'}};
        end
    end
    data.g=jsondecode(fileread(fullfile(folder,'geometry_config.json')));signature=stamp;
end
g=data.g;initial=restposes(g);names={'rear_plate','plate_top_right2','plate_bottom_right2','plate_mid3top','plate_mid3bottom','plate_top_right3','plate_bottom_right3','front_support'};
fig=figure('Name','Four-IMU shape: recorded / A+C / kinematic candidate','Color','w','Visible',opt.Visible,'Position',[30 100 1500 650]);
count=numel(opt.Modes);axesList=gobjects(count,1);patches=gobjects(8,count);labels=gobjects(9,count);hinges=gobjects(8,count);imuMarkers=gobjects(count,1);pointMarkers=gobjects(count,1);titles=gobjects(count,1);
for panel=1:count
    ax=subplot(1,count,panel,'Parent',fig);axesList(panel)=ax;hold(ax,'on');grid(ax,'on');axis(ax,'equal');
    for j=1:8
        b=g.bodies.(names{j});patches(j,panel)=patch(ax,'Vertices',b.mesh.vertices,'Faces',b.mesh.faces+1,'FaceColor',b.color(:)','EdgeColor',[.3 .3 .3],'FaceAlpha',.85);
        hinges(j,panel)=plot3(ax,nan,nan,nan,'m-','LineWidth',1.2);
    end
    imuMarkers(panel)=scatter3(ax,nan,nan,nan,25,[.1 .1 .1],'filled');
    pointMarkers(panel)=scatter3(ax,nan,nan,nan,22,[.8 .1 .1],'filled');
    for j=1:9,labels(j,panel)=text(ax,0,0,0,'','FontSize',8);end
    titles(panel)=title(ax,'','Interpreter','none','FontSize',9);
    switch lower(opt.View),case 'xz',view(ax,0,0);case 'xy',view(ax,2);otherwise,view(ax,35,25);end
    xlabel(ax,'X [mm]');ylabel(ax,'Y [mm]');zlabel(ax,'Z [mm]');
    xlim(ax,[-65 170]);ylim(ax,[-65 65]);zlim(ax,[-65 65]);
end
[~,startIndex]=min(abs(data.times-opt.Time));indices=startIndex:opt.Stride:numel(data.times);
indices=indices(1:min(numel(indices),opt.MaxFrames));clock=tic;
for k=indices
    if ~isgraphics(fig),break;end
    for panel=1:count
        mode=char(opt.Modes{panel});assert(isfield(data,mode),'Mode %s unavailable.',mode);T=struct();
        for j=1:numel(data.names)
            row=data.(mode).(data.names{j})(k,:);H=eye(4);H(1:3,1:3)=quatmat(row(4:7));H(1:3,4)=row(1:3)';T.(data.names{j})=H;
        end
        P1=pt(T.rear_plate,g.P1_rear_B_m);P2=pt(T.plate_mid3top,g.P2_midtop_B_m);
        P3=(pt(T.front_support,g.bodies.front_support.joint.anchor)+pt(T.loop_front_closure,g.bodies.loop_front_closure.joint.anchor))/2;
        imus=zeros(4,3);pivot=zeros(4,3);
        for j=1:4
            s=g.sensors(j);imus(j,:)=pt(T.(s.body),s.center_B_m)';
            RI=T.(s.body)(1:3,1:3)*s.R_BI;pivot(j,:)=imus(j,:)+(RI*s.pivot_lever_I_m(:))';
        end
        origin=P1;Q=eye(3);
        if strcmpi(opt.Frame,'world'),origin=zeros(3,1);elseif strcmpi(opt.Frame,'rear'),Q=T.rear_plate(1:3,1:3)';end
        convert=@(v)((v-origin')*Q')*1000;
        hindex=0;angles=[];
        for j=1:8
            n=names{j};b=g.bodies.(n);H=T.(n);vertices=b.mesh.vertices*H(1:3,1:3)'+H(1:3,4)';set(patches(j,panel),'Vertices',convert(vertices));
        end
        for j=1:numel(data.names)
            n=data.names{j};b=g.bodies.(n);if ~isfield(b,'joint'),continue;end
            hindex=hindex+1;a=pt(T.(n),b.joint.anchor);u=T.(n)(1:3,1:3)*b.joint.axis(:);ends=convert([(a-.006*u)';(a+.006*u)']);
            set(hinges(hindex,panel),'XData',ends(:,1),'YData',ends(:,2),'ZData',ends(:,3));
            D=b.rest_transform\(T.(b.parent)\T.(n));v=[D(3,2)-D(2,3);D(1,3)-D(3,1);D(2,1)-D(1,2)];theta=atan2(b.joint.axis(:)'*v/2,(trace(D(1:3,1:3))-1)/2);
            angles(end+1)=theta*180/pi;
        end
        ip=convert(imus);set(imuMarkers(panel),'XData',ip(:,1),'YData',ip(:,2),'ZData',ip(:,3));
        pp=convert([P1';pivot(1,:);P2';pivot(3,:);P3']);set(pointMarkers(panel),'XData',pp(:,1),'YData',pp(:,2),'ZData',pp(:,3));
        labelNames={'P1','P1''','P2','P3''','P3'};
        for j=1:4,set(labels(j,panel),'Position',ip(j,:),'String',sprintf(' IMU%d',j-1));end
        for j=1:5,set(labels(j+4,panel),'Position',pp(j,:),'String',[' ' labelNames{j}]);end
        seam=0;
        for a=[.008 .012]
            u=[a;0;.00025];v=pt(initial.plate_mid3bottom\initial.plate_mid3top,u);seam=max(seam,norm(pt(T.plate_mid3top,u)-pt(T.plate_mid3bottom,v)));
        end
        W=T.loop_front_closure*g.closure_loop_to_front;weld=norm(T.front_support(1:3,4)-W(1:3,4));
        source='estimated';if ismember(mode,{'G0','G1','G2'}),source='ORACLE diagnostic';end
        set(titles(panel),'String',sprintf('%s (%s) t=%.3f s\nseam %.3f mm | weld %.3f mm\nhinge angles %s deg',mode,source,data.times(k),1000*seam,1000*weld,sprintf('%.1f ',angles)));
        if strcmpi(opt.Frame,'world')
            center=mean(imus,1)*1000;xlim(axesList(panel),center(1)+[-120 120]);ylim(axesList(panel),center(2)+[-65 65]);zlim(axesList(panel),center(3)+[-65 65]);
        end
    end
    drawnow;
    delay=(data.times(k)-data.times(indices(1)))/opt.Speed-toc(clock);if delay>0,pause(delay);end
end
end
function R=quatmat(q)
q=q/norm(q);v=q(2:4)';K=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];R=eye(3)+2*q(1)*K+2*K*K;
end
function p=pt(T,a),p=T(1:3,1:3)*a(:)+T(1:3,4);end
function T=restposes(g)
T=struct();names=fieldnames(g.bodies);pending=true(size(names));
while any(pending)
    for j=1:numel(names)
        if ~pending(j),continue;end
        b=g.bodies.(names{j});if strcmp(b.parent,'world'),T.(names{j})=b.rest_transform;pending(j)=false;
        elseif isfield(T,b.parent),T.(names{j})=T.(b.parent)*b.rest_transform;pending(j)=false;end
    end
end
end
