%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Process_Run_Inclusions_SBM_30_11_2026
%
% One SBM run of the 30-11-2026 inclusion phantoms (<raw_sdoct>,
% read only). Called once per file by run_Inclusions_SBM_30_11_2026.sh (one
% fresh matlab -batch per file) with the workspace variable ExpName.
% Band mode 'exact': the wave is locked to DFT bin N_P, so the phasor and
% phi_acq are evaluated at f_exc itself. (Mode 'peak' scales phi_acq by
% f_peak/f_exc, which leaves a phase ramp along the slow axis.)
% Results: Results/Inclusions_30-11-2026_SBM/<ExpName>/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SDOCTDir = [jbo_paths('data') '/SD-OCT-1310nm'];
addpath(fullfile(SDOCTDir, 'Scripts'));
BatchMode = true;
CfgOverride = struct();
CfgOverride.DataDir    = jbo_paths('raw_sdoct');
CfgOverride.ResultsDir = fullfile(SDOCTDir, 'Results', 'Inclusions_30-11-2026_SBM');
CfgOverride.MakeVideos = false;
CfgOverride.MakeDepthVideo = false;
CfgOverride.MakeFullWaveDisplays = false;
CfgOverride.Band = struct('Mode', 'exact');
t0 = tic;
Main_Processing_SingleExp_SBM_SDOCT;
fprintf('DONE %s in %.1f min\n', ExpName, toc(t0)/60);
