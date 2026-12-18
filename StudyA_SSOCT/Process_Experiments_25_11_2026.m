%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 25-11-2026
%
% Process_Experiments_25_11_2026
%
% Runs Main_Processing_SingleExp_MultimerMB_EMF.m on the 25-11-2026
% acquisitions (Data/Data 25-11-2026, plan Experiment_Log_25_11_2026.xlsx):
% PC phantom, NEW 0.65 mm needle, 12 x 12 mm, QH 3 cycles, 1 Vpp.
% Settings: needle tip fitted per acquisition, NeedleRadius_mm = 1.5,
% ShaftSearch_mm = 3, videos on (cropped + _Full).
% Order (one MATLAB, sequential, to protect the RAM): 2-meridian re-checks,
% 220-340 us sweep (8 meridians), then 285 / 500 / 220 us multimeridian,
% smallest files first. Files listed in Skip are left out (to re-acquire).
% Optional workspace variables: OnlyNames, MakeVideos.
% Results: Results/Experiments_25-11-2026/<experiment>/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; close all;
Root = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];
addpath(fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Scripts'));   % Grade_25_11_2026
addpath(Root);   % Main_Processing_SingleExp_MultimerMB_EMF lives in the root
DataDir = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Data');
if ~exist('MakeVideos', 'var'), MakeVideos = true; end
Skip = {'PC_QH_285us_3c_1Vpp_450_50_100_OCE_8_30_12_12_r1', ...   % 2x the 8-mer size
        'PC_QH_285us_3c_1Vpp_450_50_100_OCE_8_30_12_12_r2', ...   % 2x the 8-mer size
        'PC_QH_285us_3c_1Vpp_450_50_100_OCE_8_30_12_12_r3', ...   % partial
        'PC_QH_220us_3c_1Vpp_450_50_100_OCE_32_30_12_12_r1'};     % header only

f = dir(fullfile(DataDir, '**', 'PC_QH_*.bin'));   % Data/<grade>/ (Grade_25_11_2026)
names = erase({f.name}, '.bin');
names = setdiff(names, Skip, 'stable');
if exist('OnlyNames', 'var'), names = names(ismember(names, OnlyNames)); end
% resume: skip acquisitions whose results and last video already exist
ResRoot = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Results');
lastOut = 'Video_EnFace_noDF_vs_DF_Full.mp4';
if ~MakeVideos, lastOut = 'Results_MMB.mat'; end
done = cellfun(@(nm) isfile(fullfile(ResRoot, Grade_25_11_2026(nm), nm, 'Results_MMB.mat')) && isfile(fullfile(ResRoot, Grade_25_11_2026(nm), nm, lastOut)), names);
names = names(~done);

% priority order
tok = regexp(names, 'QH_(\d+)us_.*_OCE_(\d+)_30_', 'tokens', 'once');
per = cellfun(@(t) str2double(t{1}), tok);
mer = cellfun(@(t) str2double(t{2}), tok);
grp = 3*ones(size(names));                       % multimeridian
grp(mer == 2) = 1;                               % re-checks
grp(mer == 8 & ~ismember(per, [500])) = 2;       % sweep (220-340 us)
pOrd = containers.Map({285, 500, 220}, {1, 2, 3});
pk = arrayfun(@(p) iff(isKey(pOrd, p), p, pOrd), per);
[~, ord] = sortrows([grp(:) pk(:) mer(:) per(:)]);
names = names(ord);
fprintf('%d acquisitions to process:\n', numel(names)); fprintf('  %s\n', names{:});
if exist('ListOnly', 'var') && ListOnly, return; end
if exist('MaxCount', 'var'), names = names(1:min(MaxCount, end)); end   % process in chunks (MCP)

for k = 1:numel(names)
    try
        runOne(names{k}, Root, DataDir, MakeVideos);
    catch ME
        fprintf(2, '%s FAILED: %s\n', names{k}, ME.message);
        for s = 1:numel(ME.stack)
            fprintf(2, '   at %s (line %d)\n', ME.stack(s).name, ME.stack(s).line);
        end
    end
    close all;
end

function runOne(ExpName, Root, DataDir, MakeVideos)
BatchMode = true; %#ok<NASGU>
CfgOverride = struct();
CfgOverride.DataDir = DataDir;
CfgOverride.ResultsDir = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Results', Grade_25_11_2026(ExpName));   % Results/<grade>/
CfgOverride.Source = struct('Estimate', true, 'MinCoherence', 0.30, 'Fixed_mm', []);
CfgOverride.NeedleRadius_mm = 1.5;
CfgOverride.ShaftSearch_mm = 3;
CfgOverride.MakeVideos = MakeVideos;
CfgOverride.MakeDepthVideo = MakeVideos;
Main_Processing_SingleExp_MultimerMB_EMF;
end

function v = iff(c, p, m)
if c, v = m(p); else, v = 4; end
end
