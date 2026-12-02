function fig = animate_single_cell_shape(folder, mode, varargin)
% Playback estimates; no video or image files are created.
% animate_single_cell_shape([], [], 'Speed', 5, 'View', '3d')
if nargin<1, folder=[]; end
if nargin<2, mode=[]; end
p=inputParser;
positive=@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0;
addParameter(p,'Speed',5,positive);
addParameter(p,'PlaybackSpeed',[],@(x)isempty(x)||positive(x));
addParameter(p,'Stride',20,@(x)positive(x)&&x==floor(x));
addParameter(p,'View','3d',@(x)any(strcmpi(x,{'3d','xy','xz'})));
addParameter(p,'ShowTruth',false,@(x)islogical(x)&&isscalar(x));
addParameter(p,'Visible','on',@(x)any(strcmpi(x,{'on','off'})));
addParameter(p,'MaxFrames',Inf,@(x)isnumeric(x)&&isscalar(x)&&x>0&&(isinf(x)||x==floor(x)));
parse(p,varargin{:});
speed=p.Results.Speed;if ~isempty(p.Results.PlaybackSpeed),speed=p.Results.PlaybackSpeed;end
r=load_single_cell_results(folder);if isempty(mode),mode=r.defaultMode;end
stride=p.Results.Stride;
if isfield(r,'recordedNodes') && ismember('Stride',p.UsingDefaults),stride=1;end
assert(any(r.imu.mode==string(mode)),'single_cell:Mode','Mode %s is not available.',string(mode));
fig=figure('Color','w','Name','Single-cell v2: four-IMU shape reconstruction','Visible',p.Results.Visible);
ax=axes(fig);times=r.times(1:stride:end);
times=times(1:min(numel(times),p.Results.MaxFrames));
start=tic;previous=struct();
for i=1:numel(times)
    if ~isgraphics(fig), break; end
    shape=plot_single_cell_shape(r,times(i),mode,'Axes',ax,'View',p.Results.View,'ShowTruth',p.Results.ShowTruth,'Previous',previous);
    previous=shape.angles;
    drawnow;
    delay=(times(i)-times(1))/speed-toc(start);
    if delay>0,pause(delay);end
end
end
