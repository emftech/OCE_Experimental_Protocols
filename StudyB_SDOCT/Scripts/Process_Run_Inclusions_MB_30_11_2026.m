%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% One multimeridian MB run of the inclusion phantoms of 30-11-2026 through
% the SD-OCT MB pipeline (no videos). Workspace: ExpName, f_exc [Hz].
% Called by run_Inclusions_MB_30_11_2026.sh (one fresh matlab -batch each).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SD = [jbo_paths('data') '/SD-OCT-1310nm']; addpath(fullfile(SD,'Scripts')); BatchMode = true;
CfgOverride = struct('DataDir',jbo_paths('raw_sdoct'),'ResultsDir',fullfile(SD,'Results','Inclusions_30-11-2026_MB'), ...
    'MakeVideos',false,'MakeDepthVideo',false,'MinimalVideos',true,'f_exc',f_exc,'Cut_Time',[1 600]);
CfgOverride.Band = struct('SearchRel',0.10,'MaxBW_Hz',300,'MinProminence_dB',3,'UsePeakFrequency',false);
t0 = tic; Main_Processing_SingleExp_MultimerMB_SDOCT; fprintf('DONE in %.1f min\n',toc(t0)/60);
