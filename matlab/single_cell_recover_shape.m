function shape = single_cell_recover_shape(g, imu, previous)
% Recover all eight plates from ESTIMATED four-IMU poses, without truth.
% Two incident nonparallel hinge axes determine each missing plate. The
% remaining one-dimensional hinge rotation minimizes a sinusoidal cost.
if nargin < 3, previous = struct(); end
poses = struct(); angles = struct(); diagnostics = struct();
imu = sortrows(imu,'imu');
if height(imu) ~= 4 || any(imu.imu ~= (0:3)')
    error('single_cell:Frame','Expected one synchronized frame with IMU0..3.');
end
for i=1:4
    s=g.sensors(i); row=imu(i,:);
    R=quatmat([row.qw row.qx row.qy row.qz]); RB=R*s.R_BI';
    T=eye(4); T(1:3,1:3)=RB; T(1:3,4)=[row.px;row.py;row.pz]-RB*s.center_B_m(:);
    poses.(s.body)=T;
end
solve('rear_plate','plate_top_right2','plate_top_right2','plate_bottom_right2','plate_bottom_right2',false);
solve('plate_mid3top','plate_top_right2','plate_mid3top','plate_top_right3','plate_top_right3',false);
solve('plate_mid3bottom','plate_bottom_right2','plate_mid3bottom','plate_bottom_right3','plate_bottom_right3',false);
solve('front_support','plate_top_right3','front_support','plate_bottom_right3','loop_front_closure',true);
poses.loop_front_closure=poses.front_support/g.closure_loop_to_front;
shape.poses=poses; shape.angles=angles; shape.diagnostics=diagnostics;
shape.P1=pt(poses.rear_plate,g.P1_rear_B_m);
shape.P2=pt(poses.plate_mid3top,g.P2_midtop_B_m);
shape.imu=[imu.px imu.py imu.pz];
shape.pivots=zeros(4,3);
for i=1:4
    row=imu(i,:);R=quatmat([row.qw row.qx row.qy row.qz]);
    shape.pivots(i,:)=shape.imu(i,:)+(R*g.sensors(i).pivot_lever_I_m(:))';
end
% Compare two waist material points in the reconstructed top/bottom plates.
T0=restposes(g); seam=zeros(2,1); anchors=[.008 0 .00025;.012 0 .00025];
for i=1:2
    b=pt(T0.plate_mid3bottom\T0.plate_mid3top,anchors(i,:));
    seam(i)=norm(pt(poses.plate_mid3top,anchors(i,:))-pt(poses.plate_mid3bottom,b));
end
shape.seamResidual=max(seam);
shape.maxHingeResidual=max(structfun(@(d)d.position_residual_m,diagnostics));
shape.determined=all(structfun(@(d)d.determined,diagnostics));

    function solve(name, known1, child1, known2, child2, loop)
        b1=g.bodies.(child1); b2=g.bodies.(child2);
        a2=b2.joint.anchor(:); u2=b2.joint.axis(:); rest2=b2.rest_transform;
        if strcmp(child2,known2)
            au=pt(rest2,a2); uu=rest2(1:3,1:3)*u2; ak=a2; uk=u2;
        else
            au=a2; uu=u2;
            if loop
                C=g.closure_loop_to_front; au=pt(inv(C),a2); uu=C(1:3,1:3)'*u2;
            end
            ak=pt(rest2,a2); uk=rest2(1:3,1:3)*u2;
        end
        target=pt(poses.(known2),ak); axisTarget=poses.(known2)(1:3,1:3)*uk;
        test=[0 pi pi/2 -pi/2]; f=zeros(1,4);
        for j=1:4, rr=residual(test(j)); f(j)=rr'*rr; end
        A=(f(1)-f(2))/2; B=(f(3)-f(4))/2; q=atan2(B,A)+pi;
        reference=0; if isfield(previous,name), reference=previous.(name); end
        q=q+2*pi*round((reference-q)/(2*pi));
        violation=max([b1.joint.range(1)-q,q-b1.joint.range(2),0]);
        enforce=true;
        if isfield(g,'kinematic_reconstruction'),enforce=g.kinematic_reconstruction.enforce_xml_joint_limits;end
        if enforce,q=max(b1.joint.range(1),min(b1.joint.range(2),q));end
        T=candidate(q);discrepancy=target-pt(T,au);T(1:3,4)=T(1:3,4)+discrepancy/2;
        poses.(name)=T; angles.(name)=q;
        diagnostics.(name)=struct('position_residual_m',norm(discrepancy)/2,...
            'axis_residual',norm(T(1:3,1:3)*uu-axisTarget),'angular_information',hypot(A,B),...
            'determined',hypot(A,B)>1e-10,'xml_limit_violation_rad',violation);
        function T=candidate(q)
            H=hinge(b1,q);
            if strcmp(child1,name), T=poses.(known1)*H; else, T=poses.(known1)/H; end
        end
        function rr=residual(q)
            T=candidate(q);rr=[(pt(T,au)-target)/(sqrt(2)*.05);T(1:3,1:3)*uu-axisTarget];
        end
    end
end
function p=pt(T,a), p=T(1:3,1:3)*a(:)+T(1:3,4); end
function T=hinge(b,q)
a=b.joint.anchor(:);u=b.joint.axis(:);K=[0 -u(3) u(2);u(3) 0 -u(1);-u(2) u(1) 0];
R=eye(3)+sin(q)*K+(1-cos(q))*K*K;H=eye(4);H(1:3,1:3)=R;H(1:3,4)=a-R*a;T=b.rest_transform*H;
end
function R=quatmat(q)
q=q/norm(q);w=q(1);v=q(2:4)';K=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];R=eye(3)+2*w*K+2*K*K;
end
function poses=restposes(g)
% Resolve parents explicitly: JSON struct field order need not be topological.
poses=struct();names=fieldnames(g.bodies);pending=true(size(names));
while any(pending)
    count=sum(pending);
    for i=1:numel(names)
        if ~pending(i),continue;end
        b=g.bodies.(names{i});
        if strcmp(b.parent,'world'), poses.(names{i})=b.rest_transform;pending(i)=false;
        elseif isfield(poses,b.parent), poses.(names{i})=poses.(b.parent)*b.rest_transform;pending(i)=false;
        end
    end
    if sum(pending)==count,error('single_cell:Tree','Unresolved body parents');end
end
end
