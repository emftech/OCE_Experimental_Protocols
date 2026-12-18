%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
%
% Process_MB_PhaseGradient_RealData
%
% Phase-speed estimation of EXPERIMENTAL Multimeridian MB-mode OCE data
% with the four strategies of the thesis: 1D PG, 1D PG-TV, 2D PG, 2D PG-TV.
%
% HOW TO USE
%   Run OCE_Processing_LiveScript_MBMultimer_v1_0 (or PP_MBmode.m) up to the
%   motion analysis, so the workspace contains:
%
%       measurement          (oct2_readRawData)
%       OCT_system           (a_scan_rate in kHz)
%       loaded_phases_Border (MotionAnalysisBorder, particle velocity,
%                             [NumMeridians*NumLatPos x Nt])
%       file                 (name of the .bin file, used for f_exc and saving)
%
%   Then run this script section by section (or paste the sections into the
%   live script).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Motion analysis (skip if loaded_phases_Border already exists)
% Same options as PP_MBmode.m. Particle velocity at the corneal/phantom
% surface, Loupas estimator over 20 px below the selected border.

if ~exist('loaded_phases_Border', 'var')
    Options.MotionType = 2;
    Options.Delta = 10;
    Options.LoupasAxialWin = 20;
    Options.SmoothingWinPer = 0.05;
    loaded_phases_Border = MotionAnalysisBorder(Cplx_Matrix, round(Border.Idx), Options);
end

%% Acquisition parameters

fs            = OCT_system.a_scan_rate*1e3;              % A-line rate [Hz]
nPosPerMer    = measurement.ScanInfo.Bframes_in_3Dscan;  % positions per meridian
nMer          = measurement.ScanInfo.No_3Dscans;         % number of meridians
scanLength_mm = measurement.ScanInfo.Ver_scan_length_mm; % meridian length [mm]

% Excitation frequency from the file name (e.g. '..._1KHz_r3.bin'),
% otherwise set it manually.
tok = regexp(file, '(\d+(?:p\d+)?)\s*[kK][hH]z', 'tokens', 'once');
if ~isempty(tok)
    f_exc = 1e3*str2double(strrep(tok{1}, 'p', '.'));
else
    f_exc = 1000; % [Hz] <- set manually
end

% Sanity check: the phase speed c = 2*pi*f/|k| is proportional to f.
[f_dom, FreqInfo] = OCE_EstimateDominantFrequency(loaded_phases_Border, fs);
fprintf('Nominal f_exc = %.1f Hz | dominant motion frequency = %.1f Hz (resolution %.1f Hz)\n', ...
    f_exc, f_dom, FreqInfo.Resolution_Hz);

figure;
plot(FreqInfo.freqs, FreqInfo.meanPower/max(FreqInfo.meanPower));
xline(f_exc, 'r--', 'f_{exc}');
xline(f_dom, 'k:', 'dominant');
xlim([0 5*f_exc]); grid on;
xlabel('Frequency [Hz]'); ylabel('Mean power (norm.)');
title('Mean spectrum of the surface particle velocity');

% Choose which frequency the estimator uses:
f_PG = f_exc;      % or f_dom if the nominal frequency is not what was delivered

%% Phase-gradient estimation: 1D PG, 1D PG-TV, 2D PG, 2D PG-TV
% Kernel: the thesis used 11 px (~0.4-0.8 wavelengths). Scale it with the
% expected wavelength lambda = c/f_PG and the spacing ds = L/(nPosPerMer-1).

Results = OCE_PG_ProcessMB(loaded_phases_Border, fs, f_PG, scanLength_mm, nPosPerMer, nMer, ...
    'KernelSize_px', 11, ...
    'R2Threshold', 0.70, ...
    'SpeedLimits', [0.5 20], ...
    'ExcludeCenterRadius_mm', 1.0, ...     % excitation probe footprint
    'GridSize', nPosPerMer, ...
    'PhasorMethod', 'dtft', ...
    'TemporalHann', true, ...
    'MuTV', [], ...                        % [] -> 0.1*median(|k|) (thesis: 250 rad/m)
    'TVIterations', 500, ...
    'TVBoundary', 'neumann', ...
    'InterpMethod1D', 'natural', ...
    'InterpMethod2D', 'linear', ...        % linear Delaunay, thesis Section 3.6.2
    'Smoothing2D', true, ...
    'KeepMovie', true);

%% Figures

figs = OCE_PG_PlotResults(Results);   % optionally 'CLim', [cmin cmax]

%% Interpolated en face movie (2D PG input)

figure;
lim = prctile(abs(Results.Movie(:)), 98);
for k = 1:4:size(Results.Movie, 3)
    h = imagesc(Results.x_mm, Results.y_mm, Results.Movie(:,:,k));
    set(h, 'AlphaData', isfinite(Results.Movie(:,:,k)));
    axis xy image; clim([-lim lim]); colormap(turbo); colorbar;
    xlabel('X [mm]'); ylabel('Y [mm]');
    title(sprintf('Interpolated en face frame, t = %.3f ms', (k-1)/fs*1e3));
    drawnow;
end

%% Optional: ROI statistics (Ep, CNR)
% Draw the inclusion first, then the background (double-click to finish).

doROIs = false;

if doROIs
    figure;
    h = imagesc(Results.x_mm, Results.y_mm, Results.Maps.PG2D_TV);
    set(h, 'AlphaData', isfinite(Results.Maps.PG2D_TV));
    axis xy image; colormap(turbo); colorbar;
    title('Draw INCLUSION ROI');
    roiInc = drawpolygon; wait(roiInc);
    title('Draw BACKGROUND ROI');
    roiBkg = drawpolygon; wait(roiBkg);

    [Xq, Yq] = meshgrid(Results.x_mm, Results.y_mm);
    Inc_Mask = inpolygon(Xq, Yq, roiInc.Position(:,1), roiInc.Position(:,2));
    Bkg_Mask = inpolygon(Xq, Yq, roiBkg.Position(:,1), roiBkg.Position(:,2)) & ~Inc_Mask;

    ROIStats = OCE_PG_ROIStats(Results, Inc_Mask, Bkg_Mask);
    disp(ROIStats);

    OCE_PG_PlotResults(Results, 'Inc_Mask', Inc_Mask, 'Bkg_Mask', Bkg_Mask);
end

%% Save

[~, Data_name] = fileparts(file);
SaveDir = fullfile('Results', Data_name, 'PhaseGradient');
if ~exist(SaveDir, 'dir')
    mkdir(SaveDir);
end

OCE_PG_PlotResults(Results, 'SaveDir', SaveDir);

ResultsToSave = rmfield(Results, intersect(fieldnames(Results), {'Movie'}));
save(fullfile(SaveDir, ['PG_Results_' Data_name '.mat']), 'ResultsToSave', 'f_exc', 'f_dom', 'f_PG', '-v7.3');
fprintf('Saved to %s\n', SaveDir);
