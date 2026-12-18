function p = jbo_paths(key)
%JBO_PATHS  Data locations for the study scripts, and the code search path.
%   p = jbo_paths(key) returns one location:
%     'data'        root folder holding the processed study data, laid out as
%                   "<data>/Experiments with SS-OCT 1300 nm (Twin OCT)/..." (Study A)
%                   and "<data>/SD-OCT-1310nm/..." (Study B)
%     'raw_sdoct'   folder with the raw SD-OCT .bin files of the inclusion campaign
%     'sim_results' Results/ folder of the simulator repository
%     'repo'        this repository
%   The first call also adds the repository code folders to the MATLAB path.
%
%   Set the locations with environment variables (JBO_DATA, JBO_RAW_SDOCT,
%   JBO_SIM_RESULTS) or edit the placeholders below. The data are not part of
%   the repository; they are available from the authors upon reasonable request.

root = fileparts(mfilename('fullpath'));
persistent pathsAdded
if isempty(pathsAdded)
    dirs = {'Codes', 'Codes_SBM_Processing', fullfile('StudyB_SDOCT','Codes'), ...
            fullfile('StudyB_SDOCT','Scripts'), 'StudyA_SSOCT', 'Manuscript_Figures'};
    for i = 1:numel(dirs)
        d = fullfile(root, dirs{i});
        if isfolder(d), addpath(genpath(d)); end
    end
    pathsAdded = true;
end

P.data        = envOr('JBO_DATA',        '<path/to/study/data>');
P.raw_sdoct   = envOr('JBO_RAW_SDOCT',   '<path/to/raw/SD-OCT/bin/files>');
P.sim_results = envOr('JBO_SIM_RESULTS', fullfile(fileparts(root), 'OCE_AcquisitionProtocols_Simulator', 'Results'));
P.repo        = root;

if nargin == 0, p = P; return; end
p = P.(key);
if startsWith(p, '<')
    error('jbo_paths:unset', 'Set %s (environment variable JBO_%s or edit jbo_paths.m).', key, upper(key));
end
end

function v = envOr(name, default)
v = getenv(name);
if isempty(v), v = default; end
end
