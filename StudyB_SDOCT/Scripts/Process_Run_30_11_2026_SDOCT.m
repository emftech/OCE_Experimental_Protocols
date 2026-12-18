%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 30-11-2026
%
% Process_Run_30_11_2026_SDOCT
%
% One run of the 30-11-2026 test runs (Data/Testing 30-11-2026) through
% the SD-OCT MATLAB framework. Called once per file by
% run_30_11_2026_SDOCT.sh (one fresh matlab -batch per file), with the
% workspace variables ExpName, Kind ('MB' | 'SBM'), Group and f_exc (Hz,
% read from the generator state in the .bin header by the run list).
% Only the en face video and one meridian / central B-scan depth video
% are written (Cfg.MinimalVideos = true, Estefano 29-11-2026).
% Results: Results/Testing_30-11-2026/<Group>/<ExpName>/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

SDOCTDir = [jbo_paths('data') '/SD-OCT-1310nm'];
addpath(fullfile(SDOCTDir, 'Scripts'));
BatchMode = true;
CfgOverride = struct();
CfgOverride.DataDir    = fullfile(SDOCTDir, 'Data', 'Testing 30-11-2026');
CfgOverride.ResultsDir = fullfile(SDOCTDir, 'Results', 'Testing_30-11-2026', Group);
CfgOverride.MakeVideos     = true;
CfgOverride.MakeDepthVideo = true;
CfgOverride.MinimalVideos  = true;
t0 = tic;
if strcmp(Kind, 'MB')
    CfgOverride.f_exc = f_exc;           % drive frequency (header generator state)
    CfgOverride.Band = struct('SearchRel', 0.10, 'MaxBW_Hz', 300, 'MinProminence_dB', 3, ...
        'UsePeakFrequency', true);
    Main_Processing_SingleExp_MultimerMB_SDOCT;
else
    Main_Processing_SingleExp_SBM_SDOCT;   % f_exc from the sidecar (bin N_P)
end
fprintf('DONE %s in %.1f min\n', ExpName, toc(t0)/60);
