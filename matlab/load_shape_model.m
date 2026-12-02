function g=load_shape_model()
% Read-only XML equality parsing; installed IMU geometry is unchanged.
root=fileparts(fileparts(mfilename('fullpath')));
g=jsondecode(fileread(fullfile(root,'config','single_cell_geometry.json')));
doc=xmlread(fullfile(root,'robot','v2','single_cell_crawler.xml'));
% Build rest tree without invoking any simulation or optimization toolbox.
names=fieldnames(g.bodies);T=struct();pending=true(size(names));
while any(pending)
    count=sum(pending);
    for i=1:numel(names)
        if ~pending(i),continue;end
        b=g.bodies.(names{i});
        if strcmp(b.parent,'world'),T.(names{i})=b.rest_transform;pending(i)=false;
        elseif isfield(T,b.parent),T.(names{i})=T.(b.parent)*b.rest_transform;pending(i)=false;end
    end
    assert(sum(pending)<count,'Unresolved body hierarchy.');
end
nodes=doc.getElementsByTagName('connect');g.shapeConnects=struct('name',{},'body1',{},'body2',{},'anchor1',{},'anchor2',{});
for i=1:nodes.getLength
    e=nodes.item(i-1);a=char(e.getAttribute('body1'));b=char(e.getAttribute('body2'));
    x=sscanf(char(e.getAttribute('anchor')),'%f');H=T.(b)\T.(a);y=H(1:3,1:3)*x+H(1:3,4);
    g.shapeConnects(i)=struct('name',char(e.getAttribute('name')),'body1',a,'body2',b,'anchor1',x,'anchor2',y);
end
nodes=doc.getElementsByTagName('weld');assert(nodes.getLength==1);
e=nodes.item(0);assert(isempty(char(e.getAttribute('relpose'))),'Explicit weld relpose not supported.');
a=char(e.getAttribute('body1'));b=char(e.getAttribute('body2'));
g.shapeWeld=struct('name',char(e.getAttribute('name')),'body1',a,'body2',b,'relativeTransform',T.(a)\T.(b));
end
