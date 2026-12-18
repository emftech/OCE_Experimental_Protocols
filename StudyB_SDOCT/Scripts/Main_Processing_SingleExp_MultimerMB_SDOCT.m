%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 26-11-2026
%
% Main_Processing_SingleExp_MultimerMB_SDOCT
%
% SD-OCT 1310 nm (50 kHz, GL2048R spectrometer, octoce-python raw files)
% port of Main_Processing_SingleExp_MultimerMB_EMF.m (Twin OCT). Same chain
% from the surface motion on (narrowband filter, needle mask, directional
% filter, 1D/2D PG and PG-TV, figures, videos, Results_MMB.mat). Changes:
%   * header: SDOCT_ReadBinHeader (OCTOCE1 + JSON) instead of the LabVIEW
%     text header; raw layout [pixel x M x position x meridian], no sync
%     samples stored (M = 450 time samples per position);
%   * complex signal: SDOCT_SpectraToCplx (median background, lambda->k
%     linearization with the detector reversed, Hann, FFT) instead of
%     MMB_ComputeCplx (the Twin swept source is k-clocked);
%   * surface: maximum of the B-mode below Cfg.MinSurf_px (the SD-OCT puts
%     the phantom surface only 8-40 px below zero delay, where FindSurface
%     and its Twin thresholds do not apply); shadowed positions (needle)
%     are interpolated and later blanked by the needle mask;
%   * the excitation frequency is NOT in the SD-OCT header or file name, so
%     it comes from Cfg.f_exc (set by the caller); Cfg.Band.UsePeakFrequency
%     then refines it to the measured peak;
%   * fs = 50 kHz, lambda_c from the calibrated k span, n = 1.4, dz from
%     the calibration.
% Called by Process_EarlyTesting_25_11_2026_SDOCT.m (BatchMode, ExpName,
% CfgOverride with DataDir, ResultsDir, f_exc, ...).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% 0. Configuration

if ~exist('BatchMode', 'var') || ~BatchMode
    clc; close all;
    BatchMode = false;
    ExpName = 'OCE_100A_8B_450M_50SS';
end

Cfg = struct();

Cfg.RootDir    = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];   % Twin pipeline codes (shared)
Cfg.SDOCTDir   = [jbo_paths('data') '/SD-OCT-1310nm'];
Cfg.DataDir    = fullfile(Cfg.SDOCTDir, 'Data');
Cfg.ResultsDir = fullfile(Cfg.SDOCTDir, 'Results');
Cfg.CodesDir   = fullfile(Cfg.RootDir, 'Codes');

% OCT system (SD-OCT 1310 nm; rate, dz and lambda_c are overwritten from
% the header / calibration in section 1)
Cfg.OCT.a_scan_rate_kHz   = 50;
Cfg.OCT.axial_pixel_res   = 4.57;    % [um, air]
Cfg.OCT.IDXrefrac         = 1.40;    % plan value (Twin runs used 1.39)
Cfg.OCT.center_wavelength = 1.358;   % [um]
Cfg.Calib = {'Reverse', true, 'Dispersion', false};   % SDOCT_Calibration options (26-11-2026 check)
Cfg.f_exc = NaN;                     % [Hz] must be set: not recorded by the SD-OCT
Cfg.MinSurf_px = 8;                  % surface search starts below the DC residual
Cfg.MinSurfAmp_dB = 70;              % weaker maxima = shadow (needle) / no surface
Cfg.ShadowMinRun = 3;                % only runs of >= 3 shadowed positions are masked (needle / shaft)
Cfg.Spectrum.Nfft = 2^14;            % full surface spectrum (0 - fs/2), Spectrum_Full

% Sizing (PP_MBmode.m)
Cfg.Cut_Depth = [1 NaN];             % end set from Cfg.MaxDepth_mm
Cfg.MaxDepth_mm = 2;                 % [mm in the phantom] SD-OCT penetration (crop of every image)
Cfg.BmodeCLimPct = [20 99.8];        % B-mode display limits (percentiles of the cropped B-mode, dB)
Cfg.Cut_Time  = [1 450];
Cfg.i_thresh  = [45 100];          % [dB] SD-OCT display range
Cfg.PeakThresMult    = 10;           % FindSurface
Cfg.PeakThresWinSize = 30;
Cfg.BmodeMaskThres   = 60;           % [dB] (SD-OCT floor ~40-50 dB)

% Surface motion (PP_MBmode.m: Loupas 10 px, Delta 5, lowess 5 %)
Cfg.Motion.MotionType      = 2;      % particle velocity
Cfg.Motion.Delta           = 5;
Cfg.Motion.LoupasAxialWin  = 10;
Cfg.Motion.SmoothingWinPer = 0.05*50/200;   % lowess window = 5 % of the record on the Twin (200 kHz, 0.11 ms);
                                             % same 0.11 ms on the SD-OCT. 0.05 at 50 kHz = 0.45 ms low-passes ~2 kHz

% Narrowband temporal filter
Cfg.Band.SearchRel        = 0.20;    % peak search window f_exc*(1 -/+ 0.2)
Cfg.Band.MaxBW_Hz         = 300;     % cap of the -3 dB width (+-150 Hz, SD-OCT plan)
Cfg.Band.MinProminence_dB = 3;
Cfg.Band.UsePeakFrequency = true;    % f_exc is only a guess on the SD-OCT: use the measured peak

% Excitation point (needle). It is located from the data (MMB_EstimateSource)
% because in the 06-10-2026 acquisitions it is ~1-2 mm away from the centre
% of the meridian pattern. Positions closer than NeedleRadius_mm to it
% (needle shaft + near field) are blanked, and the same disk is removed
% from the elastograms (previously: +-9 positions around each meridian
% centre = 1.15 mm).
Cfg.Source.Estimate       = true;
Cfg.Source.MinCoherence   = 0.30;    % below this, fall back to the scan centre
% Session-wide needle position: the needle was not moved during the
% 06-10-2026 session (all files acquired 01:01-01:29). The joint maximum of
% the coherence maps of all >= 4-meridian acquisitions
% (MMB_SourceCoherenceMap, summed) is (0.70, 1.10) mm. Single-acquisition
% fits agree at 2.9-4.5 kHz but wander at 2 kHz (lambda ~ 5.5 mm), so the
% fixed session value is used; the per-experiment fit is still reported.
% Set Fixed_mm = [] to use the per-experiment fit instead.
Cfg.Source.Fixed_mm       = [];
% !! SESSION-SPECIFIC (06-10-2026, old ~1 mm needle). For a new session /
% needle: set Fixed_mm = [] (or the new session's joint fit) and
% NeedleRadius_mm below. For the 3.54 mm FWHM needle (20-10-2026) the
% simulations show the 2D PG bias is confined to r < ~4.25 mm (2.83 sigma),
% so use NeedleRadius_mm ~ 4.25 there.
Cfg.NeedleRadius_mm       = 1.5;     % 0.65 mm needle (25-11 decision)
Cfg.ShaftZ                = 2.5;       % robust z-score of noisy (shaft) columns
Cfg.ShaftSearch_mm        = 3;

% Directional filter (outward propagation along each meridian)
Cfg.DF.SigmaKappaRel = 0.5;
Cfg.DF.SigmaFreqBins = 2;
Cfg.DF.PadFactor     = 4;

% Phase-gradient estimators (thesis: 11 px kernel, 100 x 100 grid, R2 0.7)
Cfg.PG.KernelSize_px = 11;
Cfg.PG.GridSize      = 100;
Cfg.PG.R2Threshold   = 0.70;
Cfg.PG.SpeedLimits   = [0.5 40];
Cfg.PG.MuTVRel       = 0.1;
Cfg.PG.TVIterations  = 500;

Cfg.ReverseAlternate = false;         % SD-OCT meridians: linear_bidirectional = false in the header

% Figures and videos
Cfg.ShowFigures     = ~BatchMode;
Cfg.MakeVideos      = true;
Cfg.MakeDepthVideo  = true;
Cfg.MinimalVideos   = false;           % true (29-11-2026): only Video_EnFace_noDF_vs_DF + Video_Depth_RepMeridian
Cfg.Video.Time_ini  = 10;
Cfg.Video.FrameRate = 20;
Cfg.Video.Quality   = 60;
Cfg.CLimPct         = 99;            % (kept for compatibility)
Cfg.WaveCLimPct     = 97;            % space-time maps and en face videos: +-P97 of |v|, blue-white-red
% Depth video over the B-mode (20-10-2026): blue-white-red, transparent at
% v = 0, limits = P90 of |v| over pixels with B-mode >= 90 dB (the phase of
% low-signal pixels is noise and used to set the scale to ~2.4 mm/s while
% the wave is ~0.15 mm/s rms)
Cfg.DepthVideo.CLimPct     = 90;
Cfg.DepthVideo.MinBmode_dB = 65;

% Overrides from the batch script
if exist('CfgOverride', 'var') && isstruct(CfgOverride)
    fn = fieldnames(CfgOverride);
    for i = 1:numel(fn)
        Cfg.(fn{i}) = CfgOverride.(fn{i});
    end
end

addpath(genpath(Cfg.CodesDir));
addpath(fullfile(Cfg.SDOCTDir, 'Codes', 'SDOCT_Pipeline'));
warning('off', 'signal:findpeaks:largeMinPeakHeight');
if ~Cfg.ShowFigures
    set(0, 'DefaultFigureVisible', 'off');
end

tStartAll = tic;

%% 1. Experiment parameters (.bin header) and spectrometer calibration

E = struct('Name', ExpName, 'Repetition', regexprep(ExpName, '^.*?(_\d+)?$', '$1'));
if isempty(E.Repetition), E.Repetition = '_0'; end
E.Repetition = ['rep' E.Repetition(2:end)];

hit = dir(fullfile(Cfg.DataDir, '**', [ExpName '.bin']));
if isempty(hit)
    error('Raw file %s.bin not found under %s', ExpName, Cfg.DataDir);
end
binFile = fullfile(hit(1).folder, hit(1).name);

[Hdr, headerBytes, FileCheck, ScanInfo] = SDOCT_ReadBinHeader(binFile);
if ~strcmp(ScanInfo.mode, 'MB')
    error('%s is a %s file, not MB', ExpName, ScanInfo.mode);
end
if ~FileCheck.IsComplete || FileCheck.LostBuffers > 0
    error('%s is incomplete (%.2f of %.2f GB, %d lost camera buffers).', ExpName, ...
        FileCheck.ActualBytes/1e9, FileCheck.ExpectedBytes/1e9, FileCheck.LostBuffers);
end

nS   = ScanInfo.samples_in_Aline;
nA   = ScanInfo.Alines_in_Bframe;      % M (time samples per position)
nPos = ScanInfo.Bframes_in_3Dscan;
nMer = ScanInfo.No_3Dscans;
nTot = nPos*nMer;
scanLength_mm = ScanInfo.Ver_scan_length_mm;

Cal = SDOCT_Calibration(Hdr, Cfg.Calib{:});
Cfg.OCT.a_scan_rate_kHz   = ScanInfo.line_rate_Hz/1e3;
Cfg.OCT.axial_pixel_res   = Cal.dz_air_um;
Cfg.OCT.center_wavelength = Cal.lambda_c_nm/1e3;

Cfg.Cut_Depth(2) = round(Cfg.MaxDepth_mm*1e3*Cfg.OCT.IDXrefrac/Cal.dz_air_um) + 1;
fs = Cfg.OCT.a_scan_rate_kHz*1e3;
f_exc = Cfg.f_exc;
if ~isfinite(f_exc)
    error('Cfg.f_exc must be set (the SD-OCT header does not record the excitation frequency).');
end
E.f_exc = f_exc;

% Particle velocity scale: v = lambda0/(4 pi n) * dphi * fs  [mm/s per rad]
VelScale = Cfg.OCT.center_wavelength*1e-3/(4*pi*Cfg.OCT.IDXrefrac)*fs;
% Largest sinusoidal displacement without wrapping (|dphi| < pi between A-lines)
Amax_um = Cfg.OCT.center_wavelength/(8*pi*Cfg.OCT.IDXrefrac*f_exc/fs);

outDir = fullfile(Cfg.ResultsDir, ExpName);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

fprintf('%s | %d meridians x %d positions, M = %d, L = %g mm, f_exc (guess) = %.1f Hz, A_max = %.2f um\n', ...
    ExpName, nMer, nPos, nA, scanLength_mm, f_exc, Amax_um);

%% 2. Raw data (memory-mapped) and background spectrum

m = memmapfile(binFile, 'Offset', headerBytes, 'Format', {'uint16', [nS nA nTot], 'raw'});

tIdx = Cfg.Cut_Time(1):min(Cfg.Cut_Time(2), nA);
zIdx = Cfg.Cut_Depth(1):min(Cfg.Cut_Depth(2), nS/2);
nT = numel(tIdx);
nZ = numel(zIdx);

Fringes_DC = zeros(nS, nTot);
for pos = 1:nTot
    Fringes_DC(:,pos) = median(double(m.Data.raw(:,:,pos)), 2);
end
DC_spectrum = median(Fringes_DC, 2);
clear Fringes_DC
cplxOf = @(posIdx) permute(reshape(SDOCT_SpectraToCplx( ...
    reshape(m.Data.raw(:, tIdx, posIdx), nS, []), Cal, DC_spectrum, zIdx), nZ, nT, numel(posIdx)), [3 1 2]);

%% 3. B-mode (one meridian at a time)

Bmode = zeros(nZ, nTot);
for b = 1:nMer
    posIdx = (b-1)*nPos + (1:nPos);
    C = cplxOf(posIdx);
    Bmode(:, posIdx) = mean(abs(C), 3).';
end
Bmode_IntLog = real(20*log10(Bmode));
Cfg.i_thresh = round(prctile(Bmode_IntLog(:), Cfg.BmodeCLimPct));   % display limits for this file

Xaxis = linspace(0, scanLength_mm*nMer, nTot);
Zaxis = (0:nZ-1)'*Cfg.OCT.axial_pixel_res*1e-3/Cfg.OCT.IDXrefrac;
Time  = (0:nT-2)/fs*1e3;           % [ms] (velocity = diff of phase)

%% 4. Surface detection and B-mode mask (SD-OCT: B-mode maximum)

[pkS, zS] = max(Bmode_IntLog(Cfg.MinSurf_px:end, :), [], 1);
zS = zS + Cfg.MinSurf_px - 1;
zS(pkS < Cfg.MinSurfAmp_dB) = NaN;
zS = reshape(zS, nPos, nMer);
for b = 1:nMer                       % per meridian: remove outliers, fill gaps
    zb = zS(:, b);
    ref = medfilt1(zb, 9, 'omitnan', 'truncate');
    zb(abs(zb - ref) > 6) = NaN;
    if nnz(isfinite(zb)) >= 2
        zb = fillmissing(zb, 'linear', 'EndValues', 'nearest');
    end
    zS(:, b) = round(smoothdata(zb, 'movmedian', 5));
end
Border = struct('Idx', zS(:));
sh = reshape(pkS < Cfg.MinSurfAmp_dB, nPos, nMer);
for b = 1:nMer, sh(:, b) = bwareaopen(sh(:, b), Cfg.ShadowMinRun); end
Border.Shadow = sh(:);

Bmode_Mask = Bmode_IntLog > Cfg.BmodeMaskThres;

zmm = @(idx) (idx-1)*Cfg.OCT.axial_pixel_res*1e-3/Cfg.OCT.IDXrefrac;
fig = figure('Position', [40 40 1500 560], 'Color', 'w');
imagesc(Xaxis, Zaxis, Bmode_IntLog); clim(Cfg.i_thresh); colormap(gray); hold on;
plot(Xaxis, zmm(Border.Idx), 'r', 'LineWidth', 1);
for b = 1:nMer-1, xline(scanLength_mm*b, 'y:'); end
hold off;
xlabel('x-axis (mm), meridians concatenated'); ylabel('z-axis (mm)');
title(sprintf('B-mode and detected surface - %d meridians, %s', nMer, E.Repetition));
set(gca, 'FontSize', 14);
MMB_SaveFigure(fig, fullfile(outDir, 'Bmode_Border'));

%% 5. Surface particle velocity (MotionAnalysisBorder, Loupas) + depth velocity

Options = Cfg.Motion;
Options.LineOrFrame = 1;

loaded_phases_Border = nan(nTot, nT-1);
VelDepthRaw = cell(1, nMer);

for b = 1:nMer
    posIdx = (b-1)*nPos + (1:nPos);
    C = double(cplxOf(posIdx));
    [~, V] = evalc('MotionAnalysisBorder(C, round(Border.Idx(posIdx)), Options)');
    loaded_phases_Border(posIdx,:) = V;
    if Cfg.MakeDepthVideo
        % Depth-resolved particle velocity (MotionAnalysis, frame mode, no Loupas)
        VelDepthRaw{b} = single(diff(unwrap(-angle(C), [], 3), 1, 3));   % [pos x z x t]
    end
end
clear C

loaded_phases_Border = loaded_phases_Border*VelScale;      % [mm/s]
validRow = all(isfinite(loaded_phases_Border), 2);

%% 6. Spectrum and narrowband selection (pass 1: all valid traces)

Band = MMB_SelectNarrowBand(loaded_phases_Border(validRow, :), fs, f_exc, ...
    'SearchRel', Cfg.Band.SearchRel, 'MaxBW_Hz', Cfg.Band.MaxBW_Hz, ...
    'MinProminence_dB', Cfg.Band.MinProminence_dB);
if ~Cfg.Band.UsePeakFrequency
    Band.f_an = f_exc;
    Band.f_lo = f_exc - Band.BW_Hz/2;
    Band.f_hi = f_exc + Band.BW_Hz/2;
end
f_an = Band.f_an;

fprintf('    pass 1: peak %.0f Hz (clear: %d, prominence %.1f dB), -3 dB width %.0f Hz -> band %.0f-%.0f Hz, f_an = %.0f Hz\n', ...
    Band.f_peak, Band.PeakIsClear, Band.Prominence_dB, Band.BW3dB_Hz, Band.f_lo, Band.f_hi, f_an);

%% 7. Zero-phase narrowband filtering

Frames = MMB_GaussianBandpass(loaded_phases_Border, fs, f_an, Band.BW_Hz, 2);
Frames(~validRow, :) = NaN;

%% 7b. Excitation point (needle) location and near-field mask
% Pass 1 (above): band from all valid traces. The needle itself gives
% broadband, high-amplitude traces, so once the source is located the band
% is selected again without the near-field traces (pass 2) and the
% surface motion is filtered again.

Geom = OCE_MB_MeridianGeometry(nPos, nMer, scanLength_mm, 'ReverseAlternate', Cfg.ReverseAlternate);

Src = struct('x0_mm', 0, 'y0_mm', 0, 'Offset_mm', 0, 'k_radpermm', NaN, 'c_mps', NaN, ...
    'Coherence', NaN, 'Coherence_Centered', NaN, 'c_Centered_mps', NaN, 'Used', 'centre');
if Cfg.Source.Estimate
    S_ = MMB_EstimateSource(Frames, Geom, fs, f_an);
    if S_.Coherence >= Cfg.Source.MinCoherence
        Src = S_;
        Src.Used = 'estimated';
    else
        Src.Coherence = S_.Coherence;
    end
end
Src.Fit_mm = [Src.x0_mm Src.y0_mm];           % per-experiment fit (reported)
if ~isempty(Cfg.Source.Fixed_mm)
    Src.x0_mm = Cfg.Source.Fixed_mm(1);
    Src.y0_mm = Cfg.Source.Fixed_mm(2);
    Src.Used = 'session';
end
Source_mm = [Src.x0_mm Src.y0_mm];

distSrc = hypot(Geom.X_mm(:) - Source_mm(1), Geom.Y_mm(:) - Source_mm(2));
needleTip = distSrc < Cfg.NeedleRadius_mm;

% Needle shaft: the needle enters obliquely, so each meridian crosses the
% shaft at a different point. Those columns carry large broadband motion:
% robust z-score of log(std of the raw trace) per meridian > ShaftZ, only
% within ShaftSearch_mm of the centre, dilated by +-2 positions.
sdRaw = reshape(std(loaded_phases_Border, 0, 2), nPos, nMer);
Ls = log(sdRaw);
zs = (Ls - median(Ls, 1, 'omitnan'))./(1.4826*mad(Ls, 1, 1));
% The needle body above the phantom is also detected as a "surface" much
% shallower than its neighbours: |Border - median filter(31)| > 30 px.
bRef = medfilt1(Border.Idx(:), 31, 'omitnan', 'truncate');
spike = reshape(abs(Border.Idx(:) - bRef) > 30, nPos, nMer);
shaft = (zs > Cfg.ShaftZ | spike) & abs(Geom.s_mm) < Cfg.ShaftSearch_mm;
shaft = imdilate(shaft, ones(5, 1));
needleShaft = shaft(:);

needle = needleTip | needleShaft | Border.Shadow;

% Pass 2: narrowband selection and filtering without the near-field traces
Band = MMB_SelectNarrowBand(loaded_phases_Border(validRow & ~needle, :), fs, f_exc, ...
    'SearchRel', Cfg.Band.SearchRel, 'MaxBW_Hz', Cfg.Band.MaxBW_Hz, ...
    'MinProminence_dB', Cfg.Band.MinProminence_dB);
if ~Cfg.Band.UsePeakFrequency
    Band.f_an = f_exc;
    Band.f_lo = f_exc - Band.BW_Hz/2;
    Band.f_hi = f_exc + Band.BW_Hz/2;
end
f_an = Band.f_an;
Frames = MMB_GaussianBandpass(loaded_phases_Border, fs, f_an, Band.BW_Hz, 2);
Frames(~validRow, :) = NaN;

fprintf('    pass 2: peak %.0f Hz (clear: %d), -3 dB width %.0f Hz -> band %.0f-%.0f Hz, f_an = %.0f Hz\n', ...
    Band.f_peak, Band.PeakIsClear, Band.BW3dB_Hz, Band.f_lo, Band.f_hi, f_an);
fprintf('    source at (%.2f, %.2f) mm [%s; own fit (%.2f, %.2f)], cylindrical fit: c = %.2f m/s, coherence %.2f (centred: %.2f)\n', ...
    Src.x0_mm, Src.y0_mm, Src.Used, Src.Fit_mm(1), Src.Fit_mm(2), Src.c_mps, Src.Coherence, Src.Coherence_Centered);

% Spectrum and selected band (pass 2)
sigmaG = (Band.BW_Hz/2)/sqrt(log(2));
Hg = exp(-(Band.freqs - f_an).^2/(2*sigmaG^2));
fig = figure('Position', [40 40 1100 520], 'Color', 'w');
plot(Band.freqs/1e3, Band.P_dB, 'k', 'LineWidth', 1.4); hold on;
plot(Band.freqs/1e3, 20*log10(Hg + eps), 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
inX = Band.freqs <= min(max(2.2*f_an, 8e3), fs/2);
yl = [-40 max(3, ceil(max(Band.P_dB(inX))) + 3)];
patch([Band.f_lo Band.f_hi Band.f_hi Band.f_lo]/1e3, yl([1 1 2 2]), [0.3 0.75 0.93], ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
xline(f_exc/1e3, 'r--', 'LineWidth', 1.4);
if isfinite(Band.f3dB_lo)
    xline([Band.f3dB_lo Band.f3dB_hi]/1e3, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
end
yline(-3, ':', 'Color', [0.5 0.5 0.5]);
hold off; grid on; box on;
xlim([0 min(max(2.2*f_an, 8e3), fs/2)]/1e3); ylim(yl);
xlabel('Frequency [kHz]'); ylabel('Mean power [dB, re. peak]');
legend({'Mean spectrum (surface)', 'Gaussian filter |H|', ...
    sprintf('Pass band %.0f-%.0f Hz', Band.f_lo, Band.f_hi), ...
    sprintf('f_{exc} = %.0f Hz', f_exc), sprintf('-3 dB width %.0f Hz', Band.BW3dB_Hz)}, ...
    'Location', 'northeast');
title(sprintf('Narrowband selection - f_{exc} = %.0f Hz, peak = %.0f Hz', f_exc, Band.f_peak));
set(gca, 'FontSize', 13);
MMB_SaveFigure(fig, fullfile(outDir, 'Spectrum_Band'));

% Full surface spectrum, 0 - fs/2 (pass 2 traces: valid, no needle), and the
% spectrum of every position (meridians concatenated)
Vs = loaded_phases_Border(validRow & ~needle, :);
Vs = Vs - mean(Vs, 2);
hw = hann(size(Vs, 2))';
SpecPos = nan(nTot, Cfg.Spectrum.Nfft/2);
Pall = abs(fft(loaded_phases_Border(validRow, :) - mean(loaded_phases_Border(validRow, :), 2), Cfg.Spectrum.Nfft, 2)).^2;
SpecPos(validRow, :) = Pall(:, 1:Cfg.Spectrum.Nfft/2);
Pm = mean(abs(fft(Vs.*hw, Cfg.Spectrum.Nfft, 2)).^2, 1);
fFull = (0:Cfg.Spectrum.Nfft/2-1)*fs/Cfg.Spectrum.Nfft;
PmdB = 10*log10(Pm(1:Cfg.Spectrum.Nfft/2)/max(Pm(1:Cfg.Spectrum.Nfft/2)));
fig = figure('Position', [40 40 1300 820], 'Color', 'w');
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl);
plot(ax1, fFull/1e3, PmdB, 'k', 'LineWidth', 1.2); hold(ax1, 'on');
xline(ax1, f_an/1e3, 'r--', sprintf('f_{an} = %.0f Hz', f_an), 'LineWidth', 1.2, 'LabelOrientation', 'horizontal');
if abs(f_an - 1e6/280) > 200
    xline(ax1, 1e6/280/1e3, ':', '280 \mus (3571 Hz)', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2, 'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'bottom');
end
hold(ax1, 'off'); grid(ax1, 'on'); box(ax1, 'on');
xlim(ax1, [0 fs/2]/1e3); ylim(ax1, [max(min(PmdB), -80) 3]);
ylabel(ax1, 'Mean power [dB re. max]');
title(ax1, sprintf('Full surface velocity spectrum (0 - %.0f kHz), %d positions without needle', fs/2e3, size(Vs, 1)));
set(ax1, 'FontSize', 13);
ax2 = nexttile(tl);
imagesc(ax2, fFull/1e3, 1:nTot, 10*log10(SpecPos./max(SpecPos, [], 2)));
colormap(ax2, turbo); clim(ax2, [-40 0]); cb = colorbar(ax2); ylabel(cb, 'dB re. max of each position');
hold(ax2, 'on'); for b = 1:nMer-1, yline(ax2, b*nPos + 0.5, 'w-'); end; hold(ax2, 'off');
xlim(ax2, [0 fs/2]/1e3); xlabel(ax2, 'Frequency [kHz]'); ylabel(ax2, 'Position (meridians concatenated)');
title(ax2, 'Spectrum of every position (gray = no valid surface)'); set(ax2, 'FontSize', 13, 'Color', [0.5 0.5 0.5]);
MMB_SaveFigure(fig, fullfile(outDir, 'Spectrum_Full'));
xlim(ax1, [0 8]); xlim(ax2, [0 8]); ylim(ax1, [max(min(PmdB(fFull <= 8e3)), -80)-2 3]);
title(ax1, sprintf('Surface velocity spectrum, 0 - 8 kHz, %d positions without needle', size(Vs, 1)));
MMB_SaveFigure(fig, fullfile(outDir, 'Spectrum_Full_0-8kHz'));
SpectrumFull = struct('f_Hz', fFull, 'Mean_dB', PmdB, 'PerPosition', single(SpecPos));
clear Vs Pall

% Mask of the depth video: tissue below the detected surface, no needle
% (needle columns dilated by +-3 positions so that the shaft does not set
% the color scale of the video)
needleV = imdilate(reshape(needle, nPos, nMer), ones(7, 1));
needleV = needleV(:);
VideoMask = Bmode_Mask;
for c = 1:nTot
    bI = Border.Idx(c);
    if isfinite(bI) && ~needleV(c)
        VideoMask(1:max(round(bI)-1, 0), c) = false;
    else
        VideoMask(:, c) = false;
    end
end

repPos = round(0.3*nPos);
cand = find(validRow & ~needle);
[~, k] = min(abs(cand - repPos));
repPos = cand(k);

fig = figure('Position', [40 40 1100 480], 'Color', 'w');
plot(Time, loaded_phases_Border(repPos,:), 'Color', [0.2 0.2 0.2], 'LineWidth', 1); hold on;
plot(Time, Frames(repPos,:), 'r', 'LineWidth', 1.6);
hold off; grid on;
xlabel('time (ms)'); ylabel('Particle velocity [mm/s]');
legend({'Raw (Loupas, surface)', sprintf('Narrowband %.0f-%.0f Hz (zero phase)', Band.f_lo, Band.f_hi)});
title(sprintf('Time signal at position %d (meridian %d)', repPos, ceil(repPos/nPos)));
xlim([Time(1) Time(end)]);
set(gca, 'FontSize', 13);
MMB_SaveFigure(fig, fullfile(outDir, 'TimeProfile'));

%% 8. Directional filtering (outward propagation)

FramesIn = Frames;
FramesIn(needle, :) = NaN;

[FramesDF, DFInfo] = MMB_DirectionalFilterOutward(FramesIn, Geom, fs, f_an, ...
    'SigmaKappaRel', Cfg.DF.SigmaKappaRel, 'SigmaFreqBins', Cfg.DF.SigmaFreqBins, ...
    'PadFactor', Cfg.DF.PadFactor, 'Source_mm', Source_mm);

fprintf('    directional filter: k-f peak speed %.2f m/s, outward energy %.0f %% (median over meridians)\n', ...
    DFInfo.c_kf_mps, 100*median(DFInfo.OutwardEnergyFraction));

% k-f spectrum of one meridian before / after
fig = figure('Position', [40 40 1200 480], 'Color', 'w');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
kk = DFInfo.kappa_cyc_per_mm; ff = DFInfo.f_Hz/1e3;
spB = 20*log10(DFInfo.Spec_Before/max(DFInfo.Spec_Before(:)));
spA = 20*log10(DFInfo.Spec_After/max(DFInfo.Spec_Before(:)));
ttls = {'Before (meridian 1)', 'After outward filter'};
spc = {spB, spA};
for i = 1:2
    ax = nexttile(tl);
    imagesc(ax, kk, ff, spc{i}.'); axis(ax, 'xy');
    colormap(ax, turbo); clim(ax, [-40 0]);
    xlim(ax, 4*DFInfo.kappa0_cyc_per_m*1e-3*[-1 1]); ylim(ax, 2*f_an/1e3*[-1 1]);
    xlabel(ax, '\kappa [cycles/mm]'); ylabel(ax, 'f [kHz]'); title(ax, ttls{i});
    set(ax, 'FontSize', 12);
end
cb = colorbar(ax); ylabel(cb, '|V(\kappa,f)| [dB]');
title(tl, sprintf('Wavenumber-frequency spectrum, f_{an} = %.0f Hz', f_an), 'FontWeight', 'bold');
MMB_SaveFigure(fig, fullfile(outDir, 'DirectionalFilter_kf'));

%% 9. Space-time maps (without / with directional filtering)

SpaceTime   = FramesIn   - mean(FramesIn,   2, 'omitnan');
SpaceTimeDF = FramesDF   - mean(FramesDF,   2, 'omitnan');
% Blue-white-red (white = 0), limits +-P97 of |v| of the no-DF map, needle in gray
[fig, CLst] = MMB_PlotSpaceTime({SpaceTime, SpaceTimeDF}, {'Narrowband filtered', 'Narrowband + directional (outward) filter'}, ...
    Xaxis, Time, scanLength_mm, sprintf('Space-time maps - %d meridians, f_{an} = %.0f Hz', nMer, f_an), ...
    'CLimPct', Cfg.WaveCLimPct);
MMB_SaveFigure(fig, fullfile(outDir, 'SpaceTimeMap_noDF_vs_DF'));

% '_Full' version: same data with the needle near field / shaft KEPT (DF
% re-run on the full traces) and the SAME limits, so the near field
% saturates while the far field reads exactly as in the cropped figure
FramesDFFull = MMB_DirectionalFilterOutward(Frames, Geom, fs, f_an, ...
    'SigmaKappaRel', Cfg.DF.SigmaKappaRel, 'SigmaFreqBins', Cfg.DF.SigmaFreqBins, ...
    'PadFactor', Cfg.DF.PadFactor, 'Source_mm', Source_mm);
fig = MMB_PlotSpaceTime({Frames - mean(Frames, 2, 'omitnan'), FramesDFFull - mean(FramesDFFull, 2, 'omitnan')}, ...
    {'Narrowband filtered (near field kept)', 'Narrowband + directional (outward) filter (near field kept)'}, ...
    Xaxis, Time, scanLength_mm, sprintf('Space-time maps - %d meridians, f_{an} = %.0f Hz - full, cropped-version limits', nMer, f_an), ...
    'CLim', CLst);
MMB_SaveFigure(fig, fullfile(outDir, 'SpaceTimeMap_noDF_vs_DF_Full'));

%% 10. Masked depth motion video, all meridians (PP_MBmode.m style)

if Cfg.MakeDepthVideo && Cfg.MakeVideos
    VelDepth = zeros(nZ, nTot, nT-1, 'single');
    for b = 1:nMer
        posIdx = (b-1)*nPos + (1:nPos);
        v = MMB_GaussianBandpass(VelDepthRaw{b}*VelScale, fs, f_an, Band.BW_Hz, 3);  % [pos x z x t]
        VelDepth(:, posIdx, :) = permute(v, [2 1 3]);
        VelDepthRaw{b} = [];
    end
    dvArgs = {'FrameIdx', Cfg.Video.Time_ini:nT-1, 'FrameRate', Cfg.Video.FrameRate, ...
        'MinBmode_dB', Cfg.DepthVideo.MinBmode_dB, 'IThresh', Cfg.i_thresh};
    if ~Cfg.MinimalVideos
    CLdv = MMB_WriteDepthVideo(VelDepth, Bmode_IntLog, VideoMask, Xaxis, Zaxis, Time, ...
        fullfile(outDir, 'Video_Depth_AllMeridians_Masked.mp4'), dvArgs{:}, ...
        'Quality', 50, 'CLimPct', Cfg.DepthVideo.CLimPct, ...
        'MeridianLength_mm', scanLength_mm, 'MainTitle', sprintf('%d mer, %.0f Hz |', nMer, f_an));
    end

    % '_Full': needle columns kept (tissue below the surface only), same CL
    MaskFull = Bmode_Mask;
    for c = 1:nTot
        if isfinite(Border.Idx(c))
            MaskFull(1:max(round(Border.Idx(c))-1, 0), c) = false;
        else
            MaskFull(:, c) = false;
        end
    end
    if ~Cfg.MinimalVideos
    MMB_WriteDepthVideo(VelDepth, Bmode_IntLog, MaskFull, Xaxis, Zaxis, Time, ...
        fullfile(outDir, 'Video_Depth_AllMeridians_Masked_Full.mp4'), dvArgs{:}, 'Quality', 50, 'CLim', CLdv, ...
        'MeridianLength_mm', scanLength_mm, 'MainTitle', sprintf('%d mer, %.0f Hz | near field kept |', nMer, f_an));
    end

    % Representative meridian (used in the slides): most reliable pixels,
    % ties -> closest to the needle tip; drawn along s with the tip marked
    [bRep, RepMeridian] = MMB_SelectRepresentativeMeridian(VideoMask, Bmode_IntLog, Geom, Source_mm, ...
        Cfg.DepthVideo.MinBmode_dB);
    posRep = (bRep-1)*nPos + (1:nPos);
    CLrep = MMB_WriteRepMeridianDepthVideo(VelDepth(:, posRep, :), Bmode_IntLog(:, posRep), VideoMask(:, posRep), ...
        Geom, bRep, Source_mm, Zaxis, Time, fullfile(outDir, 'Video_Depth_RepMeridian.mp4'), ...
        dvArgs{:}, 'Quality', 60, 'CLimPct', Cfg.DepthVideo.CLimPct, ...
        'MainTitle', sprintf('%d mer, meridian %d, %.0f Hz |', nMer, bRep, f_an));
    if ~Cfg.MinimalVideos
    MMB_WriteRepMeridianDepthVideo(VelDepth(:, posRep, :), Bmode_IntLog(:, posRep), MaskFull(:, posRep), ...
        Geom, bRep, Source_mm, Zaxis, Time, fullfile(outDir, 'Video_Depth_RepMeridian_Full.mp4'), ...
        dvArgs{:}, 'Quality', 60, 'CLim', CLrep, ...
        'MainTitle', sprintf('%d mer, meridian %d, %.0f Hz | near field kept |', nMer, bRep, f_an));
    end
    save(fullfile(outDir, 'RepMeridian.mat'), 'RepMeridian');
    clear VelDepth
end
clear VelDepthRaw

%% 11. Phase-gradient estimators: 1D PG, 1D PG-TV, 2D PG, 2D PG-TV

pgArgs = {'KernelSize_px', Cfg.PG.KernelSize_px, 'GridSize', Cfg.PG.GridSize, ...
    'R2Threshold', Cfg.PG.R2Threshold, 'SpeedLimits', Cfg.PG.SpeedLimits, ...
    'ExcludeCenterRadius_mm', 0, ...
    'MuTVRel', Cfg.PG.MuTVRel, 'TVIterations', Cfg.PG.TVIterations, ...
    'KeepMovie', true, 'Verbose', false};

warning('off', 'all');
Res   = OCE_PG_ProcessMB(FramesIn, fs, f_an, scanLength_mm, nPos, nMer, pgArgs{:});
ResDF = OCE_PG_ProcessMB(FramesDF, fs, f_an, scanLength_mm, nPos, nMer, pgArgs{:});
warning('on', 'all');
warning('off', 'signal:findpeaks:largeMinPeakHeight');

% Remove the needle / near-field disk around the excitation point
[XqE, YqE] = meshgrid(Res.x_mm, Res.y_mm);
NearSource = hypot(XqE - Source_mm(1), YqE - Source_mm(2)) < Cfg.NeedleRadius_mm;
names = {'PG1D', 'PG1D_TV', 'PG2D', 'PG2D_TV'};
for i = 1:4
    Res.Maps.(names{i})(NearSource) = NaN;
    ResDF.Maps.(names{i})(NearSource) = NaN;
end

Stats   = MMB_MapStats(Res.Maps);
StatsDF = MMB_MapStats(ResDF.Maps);
disp(table(Stats.Method, Stats.Median, Stats.Ep, Stats.ValidPx, StatsDF.Median, StatsDF.Ep, StatsDF.ValidPx, ...
    'VariableNames', {'Method', 'Median_noDF', 'Ep_noDF', 'Px_noDF', 'Median_DF', 'Ep_DF', 'Px_DF'}));

%% 12. Elastograms (rows: without / with directional filtering)

colT ={'1D PG', '1D PG-TV', '2D PG', '2D PG-TV'};
MapCell = cell(2, 4);
for i = 1:4
    MapCell{1, i} = Res.Maps.(names{i});
    MapCell{2, i} = ResDF.Maps.(names{i});
end
CLimE = MMB_SpeedCLim(MapCell);

fig = MMB_PlotElastogramGrid(MapCell, Res.x_mm, Res.y_mm, {'No DF', 'With DF'}, colT, CLimE, ...
    sprintf('%d Meridians, f_{an} = %.0f Hz, %s', nMer, f_an, E.Repetition), 'RowSuffix', '', 'Source_mm', Source_mm);
MMB_SaveFigure(fig, fullfile(outDir, 'Elastograms_noDF_vs_DF'));

%% 13. En face wavefield video (without / with directional filtering)

if Cfg.MakeVideos
    % Near field of the needle tip removed from the displayed wavefield
    Res.Movie(repmat(NearSource, 1, 1, size(Res.Movie, 3))) = NaN;
    ResDF.Movie(repmat(NearSource, 1, 1, size(ResDF.Movie, 3))) = NaN;
    efArgs = {'FrameIdx', Cfg.Video.Time_ini:size(Res.Movie, 3), 'FrameRate', Cfg.Video.FrameRate, ...
        'Quality', Cfg.Video.Quality, 'MainTitle', sprintf('%d mer, %.0f Hz |', nMer, f_an)};
    CLef = MMB_WriteEnFaceVideo({Res.Movie, ResDF.Movie}, {'No DF', 'With DF (outward)'}, ...
        Res.x_mm, Res.y_mm, Time, Geom, fullfile(outDir, 'Video_EnFace_noDF_vs_DF.mp4'), ...
        'CLimPct', Cfg.WaveCLimPct, efArgs{:});

    if ~Cfg.MinimalVideos
    % '_Full': movies interpolated from the traces WITH the needle rows,
    % same interpolation as OCE_PG_ProcessMB, same CL (near field saturates)
    MvFull = cell(1, 2); srcFull = {Frames, FramesDFFull};
    for k = 1:2
        MvFull{k} = OCE_MB_InterpolateEnFaceFrames(OCE_MB_ReshapeToMeridians(srcFull{k}, nPos, nMer), Geom, ...
            'GridSize', Cfg.PG.GridSize, 'InterpMethod', 'linear', 'Smoothing', true, 'Sigma_px', 0.8, 'Verbose', false);
    end
    MMB_WriteEnFaceVideo(MvFull, {'No DF (near field kept)', 'With DF (near field kept)'}, ...
        Res.x_mm, Res.y_mm, Time, Geom, fullfile(outDir, 'Video_EnFace_noDF_vs_DF_Full.mp4'), ...
        'CLim', CLef, efArgs{:});
    clear MvFull
    end
end

%% 14. Save

Res   = rmfield(Res, 'Movie');
ResDF = rmfield(ResDF, 'Movie');
DFInfo.Spec_Before = single(DFInfo.Spec_Before);
DFInfo.Spec_After  = single(DFInfo.Spec_After);
DFInfo.Hplus       = single(DFInfo.Hplus);

Info = struct();
Info.Experiment = E;
Info.Header = Hdr;
Info.Calibration = rmfield(Cal, 'W');
Info.Amax_um = Amax_um;
Info.DphiPct_pi = prctile(abs(loaded_phases_Border(validRow & ~needle, :)/VelScale), [50 90 99 99.9], 'all')/pi;   % surface |dphi| per A-line [x pi]
Info.ScanInfo = ScanInfo;
Info.FileCheck = FileCheck;
Info.ScanLength_mm = scanLength_mm;
Info.fs = fs;
Info.f_exc = f_exc;
Info.f_an = f_an;
Info.Band = rmfield(Band, {'freqs', 'P'});
Info.Spectrum_f = Band.freqs;          % full range, 0 - fs/2
Info.Spectrum_PdB = Band.P_dB;
Info.SpectrumFull = SpectrumFull;
Info.VelScale_mmps_per_rad = VelScale;
Info.RepresentativePos = repPos;
Info.Source = Src;
Info.Source_mm = Source_mm;
Info.nNeedleTip = nnz(needleTip);
Info.nNeedleShaft = nnz(needleShaft & ~needleTip);
Info.ValidSurfaceFraction = mean(validRow);
Info.Cfg = Cfg;
Info.ProcessingTime_min = toc(tStartAll)/60;

save(fullfile(outDir, 'Results_MMB.mat'), 'Res', 'ResDF', 'Stats', 'StatsDF', 'Info', 'DFInfo', ...
    'Border', 'needle', 'loaded_phases_Border', 'Frames', 'FramesDF', 'SpaceTime', 'SpaceTimeDF', ...
    'Xaxis', 'Zaxis', 'Time', 'Bmode_IntLog', 'Bmode_Mask', 'VideoMask', 'Geom', '-v7.3');

fprintf('    done in %.1f min | medians noDF: %s | DF: %s m/s\n', Info.ProcessingTime_min, ...
    mat2str(round(Stats.Median', 2)), mat2str(round(StatsDF.Median', 2)));

if ~Cfg.ShowFigures
    close all;
end
