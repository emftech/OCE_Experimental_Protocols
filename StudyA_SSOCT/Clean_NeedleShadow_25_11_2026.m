%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 26-11-2026
%
% Clean_NeedleShadow_25_11_2026
%
% Removes the needle-shadow artifact from the processed 25-11-2026
% Multimeridian MB runs (post-processing of Results_MMB.mat, the raw .bin
% files are not read again):
%   1. needle shadow detected per run from the structural intensity under
%      the surface (MMB_DetectNeedleShadow) and added to the needle mask
%      of the main pipeline (tip disk + shaft): those traces -> NaN;
%   2. directional filter re-run on the masked traces;
%   3. en face gridding with the kNN bicubic interpolation
%      (OCE_MB_KNNCubicWeights: 4 x 4 nearest valid samples of the 4 closest
%      meridians), which fills the masked area from the neighbouring
%      meridians and replaces the linear Delaunay gridding; the 1D PG
%      estimates are gridded the same way;
%   4. the four elastograms (1D PG, 1D PG-TV, 2D PG, 2D PG-TV, no DF / DF)
%      recomputed from the cleaned data, same settings as before.
%
% Per run, the replaced outputs are moved to Results/<grade>/<run>/Originals/
% (Results_MMB.mat, elastogram and space-time figures, en face videos,
% '_Full' depth videos). Run root afterwards: cleaned Results_MMB.mat,
% Elastograms_noDF_vs_DF, SpaceTimeMap_noDF_vs_DF, NeedleShadow_Detection,
% EnFace_Before_After, Video_EnFace_noDF_vs_DF.mp4 (cleaned) and the
% masked depth videos. Re-running reads Originals/Results_MMB.mat.
%
% Workspace variables: OnlyNames (cell of run names, default all runs
% with Results_MMB.mat), MakeVideos (default true).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Root = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];
ExpRoot = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments');
addpath(genpath(fullfile(Root, 'Codes')));
addpath(fullfile(ExpRoot, 'Scripts'));
set(0, 'DefaultFigureVisible', 'off');
if ~exist('MakeVideos', 'var'), MakeVideos = true; end

runDirs = [dir(fullfile(ExpRoot, 'Results', 'Q*', 'PC_QH_*', 'Results_MMB.mat')); ...
           dir(fullfile(ExpRoot, 'Results', 'Q*', 'PC_QH_*', 'Originals', 'Results_MMB.mat'))];
runPaths = unique(cellfun(@(f) regexprep(f, '/Originals$', ''), {runDirs.folder}, 'UniformOutput', false));
if exist('OnlyNames', 'var')
    [~, nm] = cellfun(@fileparts, runPaths, 'UniformOutput', false);
    runPaths = runPaths(ismember(nm, OnlyNames));
end
fprintf('%d runs to clean\n', numel(runPaths));

for kRun = 1:numel(runPaths)
    try
        cleanOne(runPaths{kRun}, MakeVideos);
    catch ME
        fprintf(2, '%s FAILED: %s\n', runPaths{kRun}, ME.message);
        for s = 1:numel(ME.stack), fprintf(2, '   at %s (line %d)\n', ME.stack(s).name, ME.stack(s).line); end
    end
    close all;
end

function cleanOne(outDir, MakeVideos)
t0 = tic;
[~, ExpName] = fileparts(outDir);
origDir = fullfile(outDir, 'Originals');
if ~exist(origDir, 'dir'), mkdir(origDir); end

% Move the outputs that the cleaning replaces (once)
toMove = {'Results_MMB.mat', 'Elastograms_noDF_vs_DF.png', 'Elastograms_noDF_vs_DF.fig', ...
    'SpaceTimeMap_noDF_vs_DF.png', 'SpaceTimeMap_noDF_vs_DF.fig', ...
    'SpaceTimeMap_noDF_vs_DF_Full.png', 'SpaceTimeMap_noDF_vs_DF_Full.fig', ...
    'Video_EnFace_noDF_vs_DF.mp4', 'Video_EnFace_noDF_vs_DF_Full.mp4', ...
    'Video_Depth_AllMeridians_Masked_Full.mp4', 'Video_Depth_RepMeridian_Full.mp4'};
for i = 1:numel(toMove)
    src = fullfile(outDir, toMove{i});
    if isfile(src) && ~isfile(fullfile(origDir, toMove{i}))
        movefile(src, fullfile(origDir, toMove{i}));
    end
end

O = load(fullfile(origDir, 'Results_MMB.mat'));
Info = O.Info; Cfg = Info.Cfg; Geom = O.Geom;
fs = Info.fs; f_an = Info.f_an; Source_mm = Info.Source_mm;
nPos = Geom.nPosPerMer; nMer = Geom.nMer; L = Info.ScanLength_mm;
E = Info.Experiment;
Frames = O.Frames;

%% 1. Needle shadow + needle mask
[shadow, SI] = MMB_DetectNeedleShadow(O.Bmode_IntLog, O.Border.Idx, Geom, Source_mm);
needleOld = O.needle(:);
mask = needleOld | shadow;
FramesIn = Frames;
FramesIn(mask, :) = NaN;

fig = figure('Position', [40 40 1300 520], 'Color', 'w');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
ax = nexttile(tl);
scatter(ax, Geom.X_mm(:), Geom.Y_mm(:), 10, SI.Deficit_dB, 'filled');
axis(ax, 'equal'); axis(ax, [-1 1 -1 1]*L/2); clim(ax, [-15 5]); colormap(ax, turbo);
cb = colorbar(ax); ylabel(cb, 'Intensity under the surface - radial median [dB]');
title(ax, sprintf('Structural intensity deficit (threshold -%.1f dB)', SI.Threshold_dB));
xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]'); set(ax, 'FontSize', 12);
ax = nexttile(tl);
cls = 1 + needleOld + 2*(shadow & ~needleOld);
cmap = [0.85 0.85 0.85; 0.20 0.45 0.80; 0.85 0.20 0.15];
scatter(ax, Geom.X_mm(:), Geom.Y_mm(:), 10, cmap(cls, :), 'filled'); hold(ax, 'on');
plot(ax, Source_mm(1), Source_mm(2), 'k+', 'MarkerSize', 14, 'LineWidth', 2); hold(ax, 'off');
axis(ax, 'equal'); axis(ax, [-1 1 -1 1]*L/2);
title(ax, sprintf('Masked: tip + shaft %d (blue), shadow %d more (red) of %d', ...
    nnz(needleOld), nnz(shadow & ~needleOld), numel(mask)));
xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]'); set(ax, 'FontSize', 12);
title(tl, sprintf('%s - needle shadow detection', strrep(ExpName, '_', '\_')), 'FontWeight', 'bold');
MMB_SaveFigure(fig, fullfile(outDir, 'NeedleShadow_Detection'));

%% 2. Directional filter on the masked traces
[FramesDF, DFInfo] = MMB_DirectionalFilterOutward(FramesIn, Geom, fs, f_an, ...
    'SigmaKappaRel', Cfg.DF.SigmaKappaRel, 'SigmaFreqBins', Cfg.DF.SigmaFreqBins, ...
    'PadFactor', Cfg.DF.PadFactor, 'Source_mm', Source_mm);

%% 3-4. kNN bicubic gridding + four estimators
pgArgs = {'KernelSize_px', Cfg.PG.KernelSize_px, 'GridSize', Cfg.PG.GridSize, ...
    'R2Threshold', Cfg.PG.R2Threshold, 'SpeedLimits', Cfg.PG.SpeedLimits, ...
    'ExcludeCenterRadius_mm', 0, 'MuTVRel', Cfg.PG.MuTVRel, 'TVIterations', Cfg.PG.TVIterations, ...
    'InterpMethod1D', 'knncubic', 'InterpMethod2D', 'knncubic', ...
    'KeepMovie', true, 'Verbose', false};
warning('off', 'all');
Res   = OCE_PG_ProcessMB(FramesIn, fs, f_an, L, nPos, nMer, pgArgs{:});
ResDF = OCE_PG_ProcessMB(FramesDF, fs, f_an, L, nPos, nMer, pgArgs{:});
warning('on', 'all');

[XqE, YqE] = meshgrid(Res.x_mm, Res.y_mm);
NearSource = hypot(XqE - Source_mm(1), YqE - Source_mm(2)) < Cfg.NeedleRadius_mm;
names = {'PG1D', 'PG1D_TV', 'PG2D', 'PG2D_TV'};
for i = 1:4
    Res.Maps.(names{i})(NearSource) = NaN;
    ResDF.Maps.(names{i})(NearSource) = NaN;
end
Stats   = MMB_MapStats(Res.Maps);
StatsDF = MMB_MapStats(ResDF.Maps);

colT = {'1D PG', '1D PG-TV', '2D PG', '2D PG-TV'};
MapCell = cell(2, 4);
for i = 1:4
    MapCell{1, i} = Res.Maps.(names{i});
    MapCell{2, i} = ResDF.Maps.(names{i});
end
CLimE = MMB_SpeedCLim(MapCell);
fig = MMB_PlotElastogramGrid(MapCell, Res.x_mm, Res.y_mm, {'No DF', 'With DF'}, colT, CLimE, ...
    sprintf('%d Meridians, f_{an} = %.0f Hz, %s - needle shadow removed, kNN bicubic', nMer, f_an, E.Repetition), ...
    'RowSuffix', '', 'Source_mm', Source_mm);
MMB_SaveFigure(fig, fullfile(outDir, 'Elastograms_noDF_vs_DF'));

% Space-time maps (needle + shadow rows in gray)
SpaceTime   = FramesIn - mean(FramesIn, 2, 'omitnan');
SpaceTimeDF = FramesDF - mean(FramesDF, 2, 'omitnan');
Xaxis = O.Xaxis; Time = O.Time;
fig = MMB_PlotSpaceTime({SpaceTime, SpaceTimeDF}, {'Narrowband filtered (needle + shadow masked)', ...
    'Narrowband + directional (outward) filter'}, Xaxis, Time, L, ...
    sprintf('Space-time maps - %d meridians, f_{an} = %.0f Hz', nMer, f_an), 'CLimPct', Cfg.WaveCLimPct);
MMB_SaveFigure(fig, fullfile(outDir, 'SpaceTimeMap_noDF_vs_DF'));

% Before / after en face frame (no DF): previous gridding = linear Delaunay
% of the traces with only the tip + shaft removed
FrOld = Frames; FrOld(needleOld, :) = NaN;
MvOld = OCE_MB_InterpolateEnFaceFrames(OCE_MB_ReshapeToMeridians(FrOld, nPos, nMer), Geom, ...
    'GridSize', Cfg.PG.GridSize, 'InterpMethod', 'linear', 'Smoothing', true, 'Sigma_px', 0.8, 'Verbose', false);
MvOld(repmat(NearSource, 1, 1, size(MvOld, 3))) = NaN;
MvNew = Res.Movie; MvNew(repmat(NearSource, 1, 1, size(MvNew, 3))) = NaN;
tF = min(round(size(MvNew, 3)/2), size(MvNew, 3));
clE = prctile(abs(MvNew(:)), Cfg.WaveCLimPct);
fig = figure('Position', [40 40 1200 540], 'Color', 'w');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
ttl = {'Before: tip + shaft removed, linear Delaunay', 'After: + shadow removed, kNN bicubic'};
mv = {MvOld, MvNew};
for i = 1:2
    ax = nexttile(tl);
    im = imagesc(ax, Res.x_mm, Res.y_mm, mv{i}(:, :, tF)); axis(ax, 'xy', 'equal', 'tight');
    set(im, 'AlphaData', isfinite(mv{i}(:, :, tF))); set(ax, 'Color', [0.6 0.6 0.6]);
    colormap(ax, MMB_RedBlue(256)); clim(ax, [-1 1]*clE);
    title(ax, ttl{i}); xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]'); set(ax, 'FontSize', 12);
end
cb = colorbar(ax); ylabel(cb, 'Particle velocity [mm/s]');
title(tl, sprintf('%s - en face frame t = %.2f ms', strrep(ExpName, '_', '\_'), Time(tF)), 'FontWeight', 'bold');
MMB_SaveFigure(fig, fullfile(outDir, 'EnFace_Before_After'));
clear MvOld

%% En face video (cleaned)
if MakeVideos
    Res.Movie(repmat(NearSource, 1, 1, size(Res.Movie, 3))) = NaN;
    ResDF.Movie(repmat(NearSource, 1, 1, size(ResDF.Movie, 3))) = NaN;
    MMB_WriteEnFaceVideo({Res.Movie, ResDF.Movie}, {'No DF', 'With DF (outward)'}, ...
        Res.x_mm, Res.y_mm, Time, Geom, fullfile(outDir, 'Video_EnFace_noDF_vs_DF.mp4'), ...
        'CLimPct', Cfg.WaveCLimPct, 'FrameIdx', Cfg.Video.Time_ini:size(Res.Movie, 3), ...
        'FrameRate', Cfg.Video.FrameRate, 'Quality', Cfg.Video.Quality, ...
        'MainTitle', sprintf('%d mer, %.0f Hz, shadow removed |', nMer, f_an));
end

%% Save (same variables as the main pipeline + cleaning info)
Res   = rmfield(Res, 'Movie');
ResDF = rmfield(ResDF, 'Movie');
DFInfo.Spec_Before = single(DFInfo.Spec_Before);
DFInfo.Spec_After  = single(DFInfo.Spec_After);
DFInfo.Hplus       = single(DFInfo.Hplus);
Info.Clean = struct('Date', '26-11-2026', 'Method', 'needle shadow (structural intensity) + kNN bicubic gridding', ...
    'ShadowInfo', rmfield(SI, {'Intensity_dB', 'Reference_dB', 'Candidates'}), ...
    'nShadow', nnz(shadow), 'nShadowExtra', nnz(shadow & ~needleOld), 'nMasked', nnz(mask), ...
    'StatsOrig', O.Stats, 'StatsDFOrig', O.StatsDF, 'Interp', 'knncubic 4 meridians x 4 samples');
Info.ProcessingTimeClean_min = toc(t0)/60;
needle = mask; %#ok<NASGU>  (pipeline name: all masked traces)
loaded_phases_Border = O.loaded_phases_Border; Border = O.Border; Zaxis = O.Zaxis; %#ok<NASGU>
Bmode_IntLog = O.Bmode_IntLog; Bmode_Mask = O.Bmode_Mask; VideoMask = O.VideoMask; %#ok<NASGU>
ShadowMask = shadow; NeedleMaskOrig = needleOld; ShadowDeficit_dB = SI.Deficit_dB; %#ok<NASGU>
save(fullfile(outDir, 'Results_MMB.mat'), 'Res', 'ResDF', 'Stats', 'StatsDF', 'Info', 'DFInfo', ...
    'Border', 'needle', 'loaded_phases_Border', 'Frames', 'FramesDF', 'SpaceTime', 'SpaceTimeDF', ...
    'Xaxis', 'Zaxis', 'Time', 'Bmode_IntLog', 'Bmode_Mask', 'VideoMask', 'Geom', ...
    'ShadowMask', 'NeedleMaskOrig', 'ShadowDeficit_dB', '-v7.3');

fprintf('%s cleaned in %.1f min | shadow +%d traces | medians noDF %s -> %s | DF %s -> %s m/s\n', ...
    ExpName, toc(t0)/60, nnz(shadow & ~needleOld), ...
    mat2str(round(O.Stats.Median', 2)), mat2str(round(Stats.Median', 2)), ...
    mat2str(round(O.StatsDF.Median', 2)), mat2str(round(StatsDF.Median', 2)));
end
