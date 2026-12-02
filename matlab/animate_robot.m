function fig=animate_robot(source,varargin)
% V2 four-IMU entry; no legacy MAT export is required.
if nargin<1 || isempty(source),source='constrained';end
switch lower(string(source))
    case 'constrained'
        fig=animate_shape_fix(varargin{:});
    case 'recorded'
        fig=animate_single_cell_shape(load_single_cell_recording(),[],'Speed',3,varargin{:});
    case 'estimated'
        fig=animate_single_cell_shape([],[],varargin{:});
    otherwise
        assert(isfolder(source),'single_cell:Input','Use constrained, recorded, estimated or a v2 results folder.');
        fig=animate_single_cell_shape(source,[],varargin{:});
end
end
