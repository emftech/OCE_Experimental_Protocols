function [T, allOK] = SBM_CheckAcquisitionConsistency(binFile, sidecarDirs)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 24-10-2026
%
% SBM_CheckAcquisitionConsistency
%
% Cross-checks, for ONE SBM acquisition, the three places where the
% acquisition parameters live:
%   1. the .bin header written by LabVIEW (HeaderBuilder.vi, from the
%      master's "Scan Parameters" cluster),
%   2. the sidecar written by the MATLAB script node (Cfg = SBM_TwinOCT_Config
%      + GUI values, Info = SBM_TwinOCT_Waveform), and
%   3. the file name (Experiment_Log_SBM convention).
% Run it right after an acquisition (on the Twin PC) or before processing.
%
%   [T, ok] = SBM_CheckAcquisitionConsistency(binFile)              % sidecar searched
%   [T, ok] = SBM_CheckAcquisitionConsistency(binFile, {sidecarDir})
%
% Header line                          GUI field            sidecar / Cfg        name
% A-lines per B-frame                  A-lines per B-frame  Info.R               (NA,NT,NB)
% Flyback duration in # A-lines        No. Sync Samples     Cfg.nTurnSamples     NT
% B-frame trigger delay in # A-lines   B-frame Signal Delay Cfg.TrigDelay        Delay
% # of B-frames in 3D scan             [3D] Vert B-frames   Info.C               -
% # of 3D repeated scans               No. Cluster          Cfg.nFrames          NF
% Horizontal / Vertical scan length    Scan Length (mm)     (volts in Cfg)       xW, yW
% Max A-lines per buffer               Max A-lines/buffer   Cfg.MaxAlinesPerBuffer -
% Date/Time scan acquisition start     (clock)              sidecar time stamp   -
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if nargin < 2, sidecarDirs = {fullfile(fileparts(fileparts(binFile)), 'Sidecars')}; end
[H, hdrBytes, FC] = SBM_ReadBinHeader(binFile);
[~, name] = fileparts(binFile);
E = SBM_ParseExperimentName(name);
[I, scFile] = SBM_FindSidecar(binFile, E, H, sidecarDirs, '');
C = I.Cfg;
P = round(C.T_excitation/C.Ts_OCT);
tStamp = regexp(scFile, 'SBM_Waveform_(\d{8}_\d{6})', 'tokens', 'once');
dt = NaN;
if ~isempty(tStamp) && ~isnat(H.Datetime)
    dt = seconds(datetime(tStamp{1}, 'InputFormat', 'yyyyMMdd_HHmmss') - H.Datetime);
end
nRowsExpected = 3 + ismember(lower(string(C.ExcMode)), ["sine", "gen_ao3", "ttl"]);
nRows = NaN;
S = load(scFile, 'waveform');
if isfield(S, 'waveform'), nRows = size(S.waveform, 1); end

rows = {
 'A-lines per B-frame (R)',            H.Alines_in_Bframe,           I.R,               NaN
 'R*C covers the frame body',          double(H.Alines_in_Bframe*H.Bframes_in_3Dscan >= I.Nbody), 1, NaN
 'Flyback = No. Sync Samples (N_turn)', H.Flyback_Aline_No,          C.nTurnSamples,    E.NT
 'B-frame trigger delay (TrigDelay)',  H.Bframe_trigger_Aline_delay, C.TrigDelay,       E.Delay
 'B-frames in 3D scan (C)',            H.Bframes_in_3Dscan,          I.C,               NaN
 '3D repeated scans (N_F)',            H.No_3Dscans,                 C.nFrames,         E.NF
 'Horizontal scan length (mm)',        H.Hor_scan_length_mm,         NaN,               E.xW_mm
 'Vertical scan length (mm)',          H.Ver_scan_length_mm,         NaN,               E.yW_mm
 'Max A-lines per buffer',             H.Max_Alines_per_buffer,      C.MaxAlinesPerBuffer, NaN
 'R <= Max A-lines per buffer',        double(H.Alines_in_Bframe <= H.Max_Alines_per_buffer), 1, NaN
 'P = T_exc/Ts (A-lines/period)',      NaN,                          P,                 E.Period_us*1e-6/C.Ts_OCT
 'A-lines per B-scan (N_A)',           NaN,                          C.nAscans,         E.NA
 'B-scans per frame (N_B)',            NaN,                          C.nBscans,         E.NB
 'File complete (frames)',             FC.CompleteFrames,            C.nFrames,         NaN
 'Sidecar stamp - header time (s)',    0,                            dt,                NaN
 'AO rows (sidecar) for ExcMode',      nRowsExpected,                nRows,             NaN
 };
Item = rows(:,1);  Header = cell2mat(rows(:,2));  Sidecar = cell2mat(rows(:,3));  Name = cell2mat(rows(:,4));
OK = true(numel(Item), 1);
for k = 1:numel(Item)
    v = [Header(k) Sidecar(k) Name(k)];  v = v(isfinite(v));
    if contains(Item{k}, 'stamp'), OK(k) = isnan(dt) || abs(dt) <= 60;   % node runs just before the scan
    else, OK(k) = isempty(v) || all(abs(v - v(1)) < 1e-6); end
end
T = table(Item, Header, Sidecar, Name, OK);
allOK = all(OK);
fprintf('\n%s\n  header %d bytes | sidecar %s | ExcMode "%s"\n', name, hdrBytes, scFile, C.ExcMode);
disp(T);
if allOK, fprintf('  ALL CONSISTENT\n');
else, fprintf(2, '  MISMATCH in: %s\n', strjoin(Item(~OK), ' | ')); end
end
