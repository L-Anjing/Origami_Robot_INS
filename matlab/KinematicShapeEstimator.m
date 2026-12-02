function s = KinematicShapeEstimator(g,p,R,previous,dt,topology)
%KINEMATICSHAPEESTIMATOR Independent eight-hinge shape candidate; base MATLAB.
% p: 4x3, R: 3x3x4. No raw IMU/recorded truth or INS feedback is read here.
% Fixed engineering scales: not a statistically optimal covariance update.
if nargin<4,previous=[];end
if nargin<5,dt=.1;end
if nargin<6,topology='waist_tree';end
seamTree=strcmp(topology,'waist_tree');
names=fieldnames(g.bodies);jointNames={};
for i=1:numel(names),if isfield(g.bodies.(names{i}),'joint'),jointNames{end+1}=names{i};end,end
assert(numel(jointNames)==8,'Expected eight physical tree hinges.');
softIndex=find(strcmp(jointNames,'plate_bottom_right2'));
rest=restTree(g);seamRest=rest.plate_mid3top\rest.plate_mid3bottom;
seamAnchor=g.shapeConnects(1).anchor2(:);seamAxis=g.shapeConnects(2).anchor2(:)-seamAnchor;seamAxis=seamAxis/norm(seamAxis);
base=R(:,:,1)*g.sensors(1).R_BI';centroid=mean(p,1)';
if isempty(previous)
    imu=array2table([(0:3)' p zeros(4,4)],'VariableNames',{'imu','px','py','pz','qw','qx','qy','qz'});
    for i=1:4,q=rotationQuaternion(R(:,:,i));imu{i,{'qw','qx','qy','qz'}}=q;end
    raw=single_cell_recover_shape(g,imu);angles=zeros(8,1);
    for i=1:8
        b=g.bodies.(jointNames{i});D=b.rest_transform\(raw.poses.(b.parent)\raw.poses.(jointNames{i}));
        angles(i)=rotationLog(D(1:3,1:3))'*b.joint.axis(:);
    end
    root=raw.poses.rear_plate(1:3,1:3);
    if seamTree
        D=seamRest\(raw.poses.plate_mid3top\raw.poses.plate_mid3bottom);
        angles(softIndex)=rotationLog(D(1:3,1:3))'*seamAxis;
    end
else
    angles=previous.angles;root=previous.poses.rear_plate(1:3,1:3);
end
x=[rotationLog(base'*root);angles];lambda=1e-3;started=tic;
r=residual(x);initialCost=.5*(r'*r);success=false;stepCount=0;nfev=1;
for iter=1:60
    J=zeros(numel(r),11);h=1e-5;
    for parameterIndex=1:11
        d=zeros(11,1);d(parameterIndex)=h;J(:,parameterIndex)=(residual(x+d)-residual(x-d))/(2*h);
    end
    nfev=nfev+22;A=J'*J;gradient=J'*r;
    if norm(gradient,Inf)<1e-6,success=true;break;end
    accepted=false;
    for trial=1:10
        parameterStep=-(A+lambda*diag(max(diag(A),1)))\gradient;
        candidate=x+parameterStep;rr=residual(candidate);nfev=nfev+1;
        if rr'*rr<r'*r
            old=r'*r;x=candidate;r=rr;lambda=max(lambda/3,1e-12);accepted=true;stepCount=stepCount+1;
            if norm(parameterStep)<1e-7*(1+norm(x)) || old-r'*r<1e-7*max(old,1),success=true;end
            break;
        end
        lambda=lambda*10;
    end
    if success,break;end
    if ~accepted,success=norm(parameterStep)<1e-7;break;end
end
poses=materialize(x);[pf,Rf]=sensors(poses);[connect,weld]=closure(poses);
violations=zeros(8,1);
physicalAngles=x(4:end);
if seamTree
    b=g.bodies.plate_bottom_right2;D=b.rest_transform\(poses.rear_plate\poses.plate_bottom_right2);
    physicalAngles(softIndex)=rotationLog(D(1:3,1:3))'*b.joint.axis(:);
end
for i=1:8,b=g.bodies.(jointNames{i});violations(i)=max([b.joint.range(1)-physicalAngles(i),physicalAngles(i)-b.joint.range(2),0]);end
s=struct('poses',poses,'positions',pf,'rotations',Rf,'angles',x(4:end), ...
    'jointNames',{jointNames},'P1',point(poses.rear_plate,g.P1_rear_B_m), ...
    'connectResiduals',connect,'weldResidual',weld,'success',success, ...
    'iterations',iter,'nfev',nfev,'acceptedSteps',stepCount,'cost',.5*(r'*r),'initialCost',initialCost, ...
    'duration_s',toc(started),'jacobianRank',rank(J),'xmlLimitViolation',violations,'physicalAngles',physicalAngles,'topology',topology, ...
    'centroidChange_m',norm(mean(pf,1)'-centroid));

    function T=tree(q)
        if seamTree
            T=struct();T.rear_plate=g.bodies.rear_plate.rest_transform;
            T.plate_top_right2=T.rear_plate*jointTransform('plate_top_right2',q);
            T.plate_mid3top=T.plate_top_right2*jointTransform('plate_mid3top',q);
            T.plate_top_right3=T.plate_mid3top*jointTransform('plate_top_right3',q);
            T.front_support=T.plate_top_right3*jointTransform('front_support',q);
            Qseam=rotationExp(seamAxis*q(softIndex));Hseam=eye(4);Hseam(1:3,1:3)=Qseam;Hseam(1:3,4)=seamAnchor-Qseam*seamAnchor;
            T.plate_mid3bottom=T.plate_mid3top*seamRest*Hseam;
            T.plate_bottom_right2=T.plate_mid3bottom/jointTransform('plate_mid3bottom',q);
            T.plate_bottom_right3=T.plate_mid3bottom*jointTransform('plate_bottom_right3',q);
            T.loop_front_closure=T.plate_bottom_right3*jointTransform('loop_front_closure',q);
            return;
        end
        T=struct();pending=true(size(names));
        while any(pending)
            count=sum(pending);
            for k=1:numel(names)
                if ~pending(k),continue;end
                b=g.bodies.(names{k});
                if ~strcmp(b.parent,'world') && ~isfield(T,b.parent),continue;end
                H=b.rest_transform;
                if isfield(b,'joint')
                    jointIndex=find(strcmp(jointNames,names{k}));u=b.joint.axis(:);a=b.joint.anchor(:);Q=rotationExp(u*q(jointIndex));
                    V=eye(4);V(1:3,1:3)=Q;V(1:3,4)=a-Q*a;H=H*V;
                end
                if strcmp(b.parent,'world'),T.(names{k})=H;else,T.(names{k})=T.(b.parent)*H;end
                pending(k)=false;
            end
            assert(sum(pending)<count,'Unresolved model tree.');
        end
    end
    function H=jointTransform(n,q)
        b=g.bodies.(n);index=find(strcmp(jointNames,n));u=b.joint.axis(:);a=b.joint.anchor(:);Qlocal=rotationExp(u*q(index));
        V=eye(4);V(1:3,1:3)=Qlocal;V(1:3,4)=a-Qlocal*a;H=b.rest_transform*V;
    end
    function [pf,Rf]=sensors(T)
        pf=zeros(4,3);Rf=zeros(3,3,4);
        for k=1:4
            b=T.(g.sensors(k).body);pf(k,:)=point(b,g.sensors(k).center_B_m)';Rf(:,:,k)=b(1:3,1:3)*g.sensors(k).R_BI;
        end
    end
    function T=materialize(z)
        T=tree(z(4:end));[centers,~]=sensors(T);Q=base*rotationExp(z(1:3));H=eye(4);
        H(1:3,1:3)=Q;H(1:3,4)=centroid-Q*mean(centers,1)';
        for k=1:numel(names),T.(names{k})=H*T.(names{k});end
    end
    function [c,w]=closure(T)
        c=zeros(3,numel(g.shapeConnects));
        for k=1:numel(g.shapeConnects)
            e=g.shapeConnects(k);c(:,k)=point(T.(e.body1),e.anchor1)-point(T.(e.body2),e.anchor2);
        end
        e=g.shapeWeld;target=T.(e.body1)*e.relativeTransform;other=T.(e.body2);
        w=[other(1:3,4)-target(1:3,4);rotationLog(target(1:3,1:3)'*other(1:3,1:3))];
    end
    function rr=residual(z)
        T=materialize(z);[pf,Rf]=sensors(T);[c,w]=closure(T);ori=zeros(3,4);
        for k=1:4,ori(:,k)=rotationLog(R(:,:,k)'*Rf(:,:,k));end
        rr=[reshape((pf-p)'/.005,[],1);ori(:)/.05;c(:)/.001;w(1:3)/.001;w(4:6)/.02];
        if seamTree
            b=g.bodies.plate_bottom_right2;H0=b.rest_transform;u=b.joint.axis(:);a=b.joint.anchor(:);
            parent=T.rear_plate;child=T.plate_bottom_right2;
            delta=point(parent,point(H0,a))-point(child,a);
            target=parent(1:3,1:3)*H0(1:3,1:3)*u;actual=child(1:3,1:3)*u;
            tangent=null(target');axisResidual=tangent'*(actual-target);
            rr=[rr;delta/.001;axisResidual/.02];
        end
        if ~isempty(previous),rr=[rr;(z(4:end)-angles)/(3*max(dt,.001))];end
    end
end
function T=restTree(g)
T=struct();names=fieldnames(g.bodies);pending=true(size(names));
while any(pending)
    count=sum(pending);
    for ii=1:numel(names)
        if ~pending(ii),continue;end
        b=g.bodies.(names{ii});
        if strcmp(b.parent,'world'),T.(names{ii})=b.rest_transform;pending(ii)=false;
        elseif isfield(T,b.parent),T.(names{ii})=T.(b.parent)*b.rest_transform;pending(ii)=false;end
    end
    assert(sum(pending)<count,'Unresolved rest tree.');
end
end
function p=point(T,a),p=T(1:3,1:3)*a(:)+T(1:3,4);end
function R=rotationExp(v)
a=norm(v);K=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];
if a<1e-8,R=eye(3)+K+.5*K*K;else,R=eye(3)+sin(a)/a*K+(1-cos(a))/a^2*K*K;end
end
function v=rotationLog(R)
q=rotationQuaternion(R);if q(1)<0,q=-q;end
s=norm(q(2:4));if s<1e-12,v=2*q(2:4)';else,v=(2*atan2(s,q(1))/s)*q(2:4)';end
end
function q=rotationQuaternion(R)
% Eigenvector form avoids the trace singularity near pi. wxyz, base MATLAB.
K=[R(1,1)-R(2,2)-R(3,3),R(2,1)+R(1,2),R(3,1)+R(1,3),R(3,2)-R(2,3); ...
 R(2,1)+R(1,2),R(2,2)-R(1,1)-R(3,3),R(3,2)+R(2,3),R(1,3)-R(3,1); ...
 R(3,1)+R(1,3),R(3,2)+R(2,3),R(3,3)-R(1,1)-R(2,2),R(2,1)-R(1,2); ...
 R(3,2)-R(2,3),R(1,3)-R(3,1),R(2,1)-R(1,2),trace(R)]/3;
[V,D]=eig(K);[~,i]=max(diag(D));q=V([4 1 2 3],i)';if q(1)<0,q=-q;end
end
