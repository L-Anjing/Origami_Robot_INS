function results = load_single_cell_results(folder)
% Load v2 estimates and model geometry. Recorded poses are evaluation only.
if nargin>0 && isstruct(folder), results=folder; return; end
if nargin < 1 || isempty(folder)
    folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'results','single_cell_research_baseline');
end
geometryFile = fullfile(folder,'geometry_config.json');
if ~isfile(geometryFile)
    geometryFile = fullfile(fileparts(folder),'geometry_config.json');
end
results.folder = folder;
results.geometry = jsondecode(fileread(geometryFile));
results.imu = readtable(fullfile(folder,'imu_states.csv'),'TextType','string');
results.navigation = readtable(fullfile(folder,'navigation.csv'),'TextType','string');
results.constraints = readtable(fullfile(folder,'pivot_constraints.csv'),'TextType','string');
results.kinematics = readtable(fullfile(folder,'kinematic_states.csv'),'TextType','string');
results.times = unique(results.imu.time_s);
results.defaultMode = 'C';
if ~any(results.imu.mode == "C"), results.defaultMode = 'N3'; end
results.baseline = struct();
manifestFile = fullfile(folder,'baseline_manifest.json');
if isfile(manifestFile), results.baseline = jsondecode(fileread(manifestFile)); end
end
