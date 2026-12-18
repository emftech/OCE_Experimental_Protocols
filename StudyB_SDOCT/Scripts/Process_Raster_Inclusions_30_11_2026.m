%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Process_Raster_Inclusions_30_11_2026
%
% One raster MB ('MBras') or raster BM ('BM', 'BMnulo') run of the
% inclusion phantoms of 30-11-2026 (SD-OCT 1310 nm), from the raw .bin to
% the 2D PG / PG-TV maps on the same 100 x 100 grid as SBM (11 px kernel
% = 1.3 mm). Workspace: ExpName. Every timing value comes from the header.
%
% Raster MB (point-wise, triggered burst): at every grid position the
%   surface particle velocity (lag-1 band phase, 90 px below the surface)
%   over the M A-lines is Hann-windowed and projected on exp(-j w t), as
%   the simulator does (PhaseGradient2D_FromSims_v3).
% Raster BM (continuous scan, NOT synchronized): the generator runs on its
%   own clock during the whole cluster; each sweep start is time-stamped
%   (<name>_BM_tiempos.json, PFI13 reference). The surface displacement
%   phase of every A-line and repetition is fitted by least squares with
%   d_bm(x) = Re{U(x) exp(j w t_bm(x))} + beta_bm + gamma(x),
%   t_bm = sweep start (see the time-model note below), beta = bulk phase per sweep.
%   The clock mismatch eps (generator vs DAQ) adds w eps t, i.e. a phase
%   ramp across the B-scans (acquired one after another); it is estimated
%   from the coherence of an outward cylindrical wave and removed.
% Orientation: the raster surface map is matched to the SBM surface map of
%   the same phantom (4 flips tested), so that maps share the SBM galvo
%   frame (x right, y ascending; displayed y down).
% Results: Results/Inclusions_30-11-2026_RasterMB|RasterBM/<ExpName>/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L,'SD-OCT-1310nm'); T = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing'))); addpath(fullfile(SD,'Codes','SDOCT_Pipeline'));
set(0,'DefaultFigureVisible','off'); t0 = tic;
DataDir = fullfile(SD,'Data','Inclusions 30-11-2026'); binFile = fullfile(DataDir,[ExpName '.bin']);
ssd = fullfile(jbo_paths('raw_sdoct'),[ExpName '.bin']);
if ~isfile(binFile) || (isfile(ssd) && dir(binFile).bytes ~= dir(ssd).bytes), binFile = ssd; end   % copy not finished yet
isBM = contains(ExpName,'_BM'); kind = 'RasterMB'; if isBM, kind = 'RasterBM'; end
TimeModel = getenv('RASTER_TIMEMODEL'); if isempty(TimeModel), TimeModel = 'sweep'; end   % 'sweep' (default) | 'aline' (+ (x-1) Ts)
sfx = ''; if strcmp(TimeModel,'aline'), sfx = '_AlineTiming'; end
outDir = fullfile(SD,'Results',['Inclusions_30-11-2026_' kind sfx],ExpName); if ~isfolder(outDir), mkdir(outDir); end
C = struct('n',1.40,'MinSurf_px',8,'MinSurfAmp_dB',70,'MaxDepth_mm',2,'BandDepth_px',90,'NeedleRadius_mm',1.5, ...
    'Kernel',11,'R2',0.7,'Lim',[0.5 40],'MuTV',0.1,'TVit',500,'Grid',100);

%% 1. Header and calibration
[Hdr, hB, Chk] = SDOCT_ReadBinHeader(binFile); Sc = Hdr.scan;
if ~Chk.IsComplete || Chk.LostBuffers > 0, warning('%s incomplete or lost buffers', ExpName); end
Cal = SDOCT_Calibration(Hdr, 'Reverse', true, 'Dispersion', false);
fs = Hdr.hardware.effective_line_rate_hz; Ts = 1/fs; sh = Hdr.planned_shape(:)'; nS = sh(end);
nZ = round(C.MaxDepth_mm*1e3*C.n/Cal.dz_air_um) + 1; zIdx = 1:nZ;
if isBM
    f = Hdr.bm_excitation.frequency_hz; nB = sh(1); M = sh(2); nA = sh(3);   % [bscan m aline pixel]
    m = memmapfile(binFile,'Offset',hB,'Format',{'uint16',[nS nA M nB],'raw'});
else
    f = Hdr.generator.state.ch1_frequency_hz; nB = sh(1); nA = sh(2); M = sh(3); % [bscan aline m pixel]
    m = memmapfile(binFile,'Offset',hB,'Format',{'uint16',[nS M nA nB],'raw'});
end
w = 2*pi*f; Lx = Sc.x_length_mm; Ly = Sc.y_length_mm;
fprintf('%s | %s, %d B-scans x %d A-lines x M = %d, f = %.2f Hz, %g x %g mm\n', ExpName, kind, nB, nA, M, f, Lx, Ly);

%% 2. DC spectrum, B-mode and surface
sub = [];
for b = round(linspace(1, nB, min(nB, 6))), R = reshape(m.Data.raw(:,:,:,b), nS, []); sub = [sub double(R(:, 1:10:end))]; end %#ok<AGROW>
DC = median(sub, 2); clear sub R
Bm = zeros(nB, nA); zS = zeros(nB, nA); BandAll = cell(nB,1);
for b = 1:nB
    R = reshape(m.Data.raw(:,:,:,b), nS, []);
    Cx = SDOCT_SpectraToCplx(R, Cal, DC, zIdx);                     % [nZ x (dim2*dim3)]
    if isBM, Cx = reshape(Cx, nZ, nA, M); else, Cx = permute(reshape(Cx, nZ, M, nA), [1 3 2]); end  % [nZ x nA x M]
    A = mean(abs(Cx), 3); Ad = 20*log10(A);
    [pk, z] = max(Ad(C.MinSurf_px:end, :), [], 1); z = z + C.MinSurf_px - 1; z(pk < median(pk) - 15) = NaN;
    z = fillmissing(z, 'linear', 'EndValues', 'nearest'); z = round(smoothdata(z, 'movmedian', 5));
    zS(b,:) = z; Bm(b,:) = pk;
    rows = min(max(z + (0:C.BandDepth_px-1)', 1), nZ);              % [nBand x nA]
    Bd = zeros(C.BandDepth_px, nA, M, 'like', single(1i));
    for a = 1:nA, Bd(:, a, :) = single(Cx(rows(:,a), a, :)); end
    BandAll{b} = Bd;
end
clear Cx R
shadow = Bm < median(Bm(:)) - 15;                                % shadow: surface 15 dB below the median (needle)
x = linspace(-Lx/2, Lx/2, nA); y = linspace(-Ly/2, Ly/2, nB);

%% 3. Motion and harmonic
if ~isBM
    % surface particle velocity (lag-1 band correlation), Hann-windowed DFT at f
    U = complex(nan(nB, nA)); SNR = nan(nB, nA); tt = (0:M-2)'*Ts; hw = hann(M-1);
    fq = f + (-6:6)*fs/(M-1);                                         % neighbouring bins for the SNR
    E = exp(-1j*2*pi*tt*fq);
    for b = 1:nB
        Bd = BandAll{b};
        dphi = squeeze(angle(sum(Bd(:,:,2:end).*conj(Bd(:,:,1:end-1)), 1)));   % [nA x M-1]
        v = -dphi.'; v = v - mean(v, 1);                                % Loupas sign, [M-1 x nA]
        P = (2/sum(hw))*((v.*hw).' * E);                                % [nA x 13]
        U(b,:) = P(:,7).'; SNR(b,:) = 20*log10(abs(P(:,7))./median(abs(P(:,[1:4 10:13])),2)).';
    end
    Eps = struct('ppm', NaN, 'Note', 'triggered burst per position: no free-running clock'); Fscan = struct('f_nominal_Hz', f, 'f_peak_Hz', f);
    TotalTime_s = nB*nA*Hdr.synchronization.mb_period_us*1e-6;
else
    J = jsondecode(fileread(fullfile(fileparts(binFile), [ExpName '_BM_tiempos.json'])));
    tsw = J.clusters(1).sweep_start_s(:); if numel(tsw) ~= M*nB, error('timestamps: %d, expected %d', numel(tsw), M*nB); end
    tsw = reshape(tsw, M, nB);                                         % sweeps in order (B-scan, repetition)
    Dall = cell(nB,1); Tall = Dall;
    for b = 1:nB
        Bd = BandAll{b}; s0 = mean(Bd, 3);
        Dall{b} = double(squeeze(-angle(sum(Bd.*conj(s0), 1))));        % [nA x M] displacement phase
        % Time model: every A-line of a sweep at the sweep start. Including the in-sweep delay (x-1)Ts imprints
        % f*nA*Ts cycles of ramp along x (7 cycles at 1000 Hz), which is not physical: the wavefield is
        % only recovered with the sweep-start time (checked on IN06en10/IE06en10 at 1000 Hz, 17-12-2026).
        Tall{b} = repmat(tsw(:,b).', nA, 1); if strcmp(TimeModel,'aline'), Tall{b} = Tall{b} + (0:nA-1)'*Ts; end
    end
    % effective drive frequency: peak of the fitted harmonic power within the B-scans (f0 +- 20 Hz)
    fr = f + (-20:0.05:20); Pw = zeros(size(fr));
    for b = 1:nB
        D = Dall{b}; D = D - median(D, 1, 'omitnan'); D = D - mean(D, 2, 'omitnan'); D(~isfinite(D)) = 0;
        for k = 1:numel(fr), Pw(k) = Pw(k) + mean(abs(sum(D.*exp(-1j*2*pi*fr(k)*Tall{b}), 2)).^2); end
    end
    [~, k] = max(Pw); f_nom = f; f_peak = fr(k); f = f_peak; w = 2*pi*f;   % fit at the peak (nominal at 1000 Hz; offset at 1515 Hz, reported)
    fprintf('    harmonic power peak at %.2f Hz (nominal %.2f, offset %+.2f Hz, used in the fit)\n', f_peak, f_nom, f_peak - f_nom);
    U = complex(nan(nB, nA)); SNR = nan(nB, nA); Res = nan(nB,1);
    for b = 1:nB
        [U(b,:), SNR(b,:), Res(b)] = fitBM(Dall{b}, Tall{b}, w);
    end
    Fscan = struct('f_Hz', fr, 'Power', Pw, 'f_nominal_Hz', f_nom, 'f_peak_Hz', f_peak);
    tB = mean(tsw, 1)';                                                % mean time of each B-scan
    TotalTime_s = tsw(end) - tsw(1) + Hdr.bm_excitation.sweep_period_us*1e-6;
end
clear BandAll

%% 4. Orientation (match to the SBM surface map of the same phantom)
ph = ExpName(1:8); ds = dir(fullfile(SD,'Results','Inclusions_30-11-2026_SBM',[ph '_SBM_*'],'Results_SBM.mat'));
Q = load(fullfile(ds(1).folder, ds(1).name), 'Border', 'x_mm', 'y_mm', 'Info');
Ssbm = reshape(Q.Border.Idx(flipud(Q.Info.SBM.PixelIdx)), size(Q.Info.SBM.PixelIdx)); Ssbm = double(Ssbm);
[Xs, Ys] = meshgrid(linspace(-5.5,5.5,45)); A0 = interp2(Q.x_mm, Q.y_mm, Ssbm, Xs, Ys); A0 = detr(A0, Xs, Ys);
% all octoce raster runs share one trajectory: no flip (IN06en10 raster BM 0.93, raster MB 0.56 with no flip);
% the correlation of each run with the SBM surface map is reported as a check
flips = [0 0]; best = corr(A0(:), reshape(detr(interp2(x, y, zS, Xs, Ys), Xs, Ys), [], 1), 'rows', 'complete');
fl = @(A) flipIt(A, flips);
U = fl(U); SNR = fl(SNR); zS = fl(zS); shadow = fl(shadow); Bm = fl(Bm);
if isBM && flips(2), tB = flipud(tB); end
fprintf('    orientation: flip x %d, flip y %d (surface correlation with SBM %.2f)\n', flips, best);

%% 5. Source, clock mismatch (BM), needle mask
U(shadow) = NaN;
[Src, s0] = srcOrSBM(U, x, y, f, Q.Info.Source_mm);
if isBM
    [X, Y] = meshgrid(x, y); r = hypot(X - s0(1), Y - s0(2)); tt = repmat(tB - tB(1), 1, nA);
    ok = isfinite(U) & r > C.NeedleRadius_mm + 0.5 & r < 5.5; u = U(ok)./abs(U(ok)); wgt = abs(U(ok)); rr = r(ok); tq = tt(ok);
    ppm = -300:2:300; kk = 0.2:0.01:4; Coh = zeros(numel(ppm), 1); kb = Coh;
    for i = 1:numel(ppm)
        ui = u.*exp(-1j*w*ppm(i)*1e-6*tq);
        G = abs(sum(wgt.*ui.*exp(1j*rr*kk), 1))/sum(wgt); G2 = abs(sum(wgt.*conj(ui).*exp(1j*rr*kk), 1))/sum(wgt);
        [Coh(i), j] = max(max(G, G2)); kb(i) = kk(j);
    end
    [cm, i] = max(Coh); if i > 1 && i < numel(ppm), d2 = (Coh(i+1) - Coh(i-1))/2/(Coh(i+1) - 2*Coh(i) + Coh(i-1)); else, d2 = 0; end
    eh = ppm(i) - 2*d2;
    Eps = struct('ppm', eh, 'Coherence', cm, 'Coherence_at0', Coh(ppm==0), 'k_radpermm', kb(i), ...
        'PhaseRamp_rad', w*eh*1e-6*(tB(end) - tB(1)), 'Span_s', tB(end) - tB(1), 'Grid_ppm', ppm, 'Curve', Coh);
    U0 = U; U = U.*exp(-1j*w*eh*1e-6*(tt));
    fprintf('    clock mismatch: %.1f ppm (coherence %.3f vs %.3f at 0), phase ramp across the B-scans %.2f rad over %.2f s\n', ...
        eh, cm, Eps.Coherence_at0, Eps.PhaseRamp_rad, Eps.Span_s);
    [Src, s0] = srcOrSBM(U, x, y, f, Q.Info.Source_mm);
else
    U0 = U;
end
needle = SBM_NeedleMask(x, y, s0, C.NeedleRadius_mm);
hole = ~isfinite(U) & ~needle; big = bwareaopen(hole, 6);               % fill isolated dropouts (< 6 px), keep large shadows
if any(hole(:) & ~big(:)), Ur = fillmissing2(real(U), 'linear'); Ui = fillmissing2(imag(U), 'linear'); fillm = hole & ~big; U(fillm) = Ur(fillm) + 1j*Ui(fillm); end
U(needle | big) = NaN;
fprintf('    source (%.2f, %.2f) mm [%s], fit coherence %.2f, c_fit %.2f m/s\n', s0, Src.Used, Src.Coherence, Src.c_mps);

%% 6. Directional filter and 2D PG / PG-TV on the 100 x 100 grid (11 px = 1.3 mm)
UDF = SBM_DirectionalFilterOutward2D(U, x, y, s0, 'NSectors', 8, 'SigmaKappaRel', 0.5, 'PadFactor', 4);
UDFc = SBM_DirectionalFilterOutward2D(conj(U), x, y, s0, 'NSectors', 8, 'SigmaKappaRel', 0.5, 'PadFactor', 4);
if sum(abs(UDFc(:)).^2, 'omitnan') > sum(abs(UDF(:)).^2, 'omitnan'), UDF = UDFc; DFconj = true; else, DFconj = false; end
UDF(needle | ~isfinite(U)) = NaN;
Maps = struct();
for k = 1:2
    V = U; if k == 2, V = UDF; end
    if nA > C.Grid
        Vs = movmean(V, round(nA/C.Grid), 2, 'omitnan'); Vs(~isfinite(V)) = NaN; ix = round(linspace(1, nA, C.Grid)); V = Vs(:, ix); xv = linspace(x(1), x(end), C.Grid);
    else
        xv = x;
    end
    [Uq, xq, yq] = SBM_InterpolateSquare(V, xv, y, 'spline', C.Grid);
    ws = warning('off','all');
    O = OCE_PG2D(Uq, xq, yq, fs, f, 'InputIsPhasor', true, 'KernelSize_px', C.Kernel, 'R2Threshold', C.R2, ...
        'SpeedLimits', C.Lim, 'MuTVRel', C.MuTV, 'TVIterations', C.TVit, 'Verbose', false); warning(ws);
    nr = SBM_NeedleMask(xq, yq, s0, C.NeedleRadius_mm); PG = O.Elastogram_2DPG_Masked; TV = O.Elastogram_2DPG_TV_Masked; PG(nr) = NaN; TV(nr) = NaN;
    nm = {'noDF','DF'}; Maps.(nm{k}) = struct('PG', PG, 'TV', TV, 'x', xq, 'y', yq);
end

%% 7. Figures and save
fg = figure('Color','w','Position',[0 0 1800 820]); tl = tiledlayout(fg,2,4,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); imagesc(ax, x, y, zS); axis(ax,'image','ij'); colorbar(ax); title(ax,'Surface depth [px]');
ax = nexttile(tl); h = imagesc(ax, x, y, angle(U)); set(h,'AlphaData',isfinite(U)); axis(ax,'image','ij'); colormap(ax, SBM_PhaseCmap); clim(ax,[-pi pi]); title(ax,'Wave phase (needle masked)');
ax = nexttile(tl); imagesc(ax, x, y, SNR); axis(ax,'image','ij'); colorbar(ax); clim(ax,[0 30]); title(ax,'Harmonic SNR [dB]');
ax = nexttile(tl);
if isBM, plot(ax, Eps.Grid_ppm, Eps.Curve, 'k-', 'LineWidth', 1.5); xline(ax, Eps.ppm, 'r--'); xlabel(ax,'\epsilon [ppm]'); ylabel(ax,'coherence'); title(ax, sprintf('Clock mismatch %.1f ppm', Eps.ppm)); grid(ax,'on');
else, h = imagesc(ax, x, y, abs(U)); set(h,'AlphaData',isfinite(U)); axis(ax,'image','ij'); colorbar(ax); title(ax,'|U|'); end
nm = {'noDF','DF'}; es = {'PG','TV'}; ttl = {'2D PG','2D PG-TV'};
for k = 1:2, for e = 1:2
    ax = nexttile(tl); q = Maps.(nm{k}); E = q.(es{e}); h = imagesc(ax, q.x, q.y, E); set(h,'AlphaData',isfinite(E)); axis(ax,'image','ij');
    set(ax,'Color',[.15 .15 .15]); colormap(ax, turbo); clim(ax,[2 10]); colorbar(ax); title(ax, sprintf('%s, %s: median %.2f m/s', ttl{e}, nm{k}, median(E(:),'omitnan')));
    hold(ax,'on'); plot(ax, s0(1), s0(2), 'w+', 'MarkerSize', 10, 'LineWidth', 2); hold(ax,'off');
end, end
title(tl, {strrep(ExpName,'_',' '), 'galvo frame, x right, y down (not rotated)'}, 'FontWeight', 'bold');
exportgraphics(fg, fullfile(outDir, 'Overview.png'), 'Resolution', 130); close(fg);
Info = struct('Kind', kind, 'TimeModel', TimeModel, 'f_Hz', f, 'Fscan', Fscan, 'nB', nB, 'nA', nA, 'M', M, 'Lx', Lx, 'Ly', Ly, 'Flips', flips, 'OrientCorr', best, ...
    'Source', Src, 'Source_mm', s0, 'Eps', Eps, 'DFconj', DFconj, 'TotalTime_s', TotalTime_s, 'SNR_med_dB', median(SNR(~needle & isfinite(U)),'omitnan'), ...
    'Amp_med', median(abs(U(isfinite(U)))), 'ProcessingTime_min', toc(t0)/60, 'Header', Hdr);
save(fullfile(outDir, 'Results_Raster.mat'), 'U', 'U0', 'UDF', 'x', 'y', 'zS', 'Bm', 'SNR', 'needle', 'shadow', 'Maps', 'Info', '-v7.3');
fprintf('DONE %s in %.1f min | TV noDF %.2f, DF %.2f m/s | SNR %.1f dB\n', ExpName, toc(t0)/60, median(Maps.noDF.TV(:),'omitnan'), median(Maps.DF.TV(:),'omitnan'), Info.SNR_med_dB);

function [u, snr, res] = fitBM(d, t, w)
% LS fit of d = a cos(wt) + c sin(wt) + beta_m + gamma(x), alternating over beta (bulk per sweep)
[nA, M] = size(d); beta = zeros(1, M); u = complex(nan(1, nA)); snr = nan(1, nA);
for it = 1:4
    Rm = nan(nA, M);
    for a = 1:nA
        y = d(a,:) - beta; if any(~isfinite(y)), continue, end
        A = [cos(w*t(a,:))' sin(w*t(a,:))' ones(M,1)]; p = A\y'; Rm(a,:) = (A*p)' - p(3);
        if it == 4, u(a) = p(1) - 1j*p(2); r = y' - A*p; snr(a) = 20*log10(hypot(p(1),p(2))/max(std(r)*sqrt(2/M), eps)); end
    end
    beta = median(d - Rm - median(d - Rm, 2, 'omitnan'), 1, 'omitnan'); beta(~isfinite(beta)) = 0;
end
res = median(snr, 'omitnan');
end
function [Src, s0] = srcOrSBM(U, x, y, f, sSBM)
% needle from the cylindrical fit; if it is weak (coherence < 0.3) or > 1.5 mm from the needle of the
% SBM runs of the same phantom (needle not moved during the session), use the SBM position
[Src, ~] = SBM_EstimateSource(U, x, y, f); s0 = [Src.x0_mm Src.y0_mm]; Src.Used = 'fit';
if Src.Coherence < 0.3 || hypot(s0(1) - sSBM(1), s0(2) - sSBM(2)) > 1.5, s0 = sSBM(:)'; Src.Used = 'SBM session'; end
end
function A = detr(A, X, Y)
ok = isfinite(A); p = [X(ok) Y(ok) ones(nnz(ok),1)]\A(ok); A = A - (p(1)*X + p(2)*Y + p(3));
end
function A = flipIt(A, f)
if f(1), A = fliplr(A); end, if f(2), A = flipud(A); end
end
