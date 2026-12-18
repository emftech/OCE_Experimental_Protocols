%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Background / inclusion statistics of the point-wise raster MB (MBras) and
% raster BM runs of 30-11-2026 (IN06en10, IE06en10), with the same ROI rule
% and inclusion outlines as the SBM analysis:
%   inclusion  = inside the ellipse (counted only with >= 1 mm^2 valid),
%   background = outside 1.3x the ellipse and within 5 mm of the needle,
%   needle disc of 1.5 mm excluded (already NaN in the maps).
% CNR = |m_bg - m_inc| / sqrt((s_bg^2 + s_inc^2)/2), Ep = std/mean of the background.
% Grade: usable    : inclusion measured, Ep_bg <= 25 %, harmonic SNR >= 10 dB
%        caveats   : inclusion measured, Ep_bg <= 40 %
%        not usable: otherwise (reason given)
% Figures: galvo frame y down, and ThesisView (rotated 180 deg, x' = -x, y' = -y).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L  = jbo_paths('data');
R  = fullfile(L,'SD-OCT-1310nm','Results');
MJ = fullfile(L,'SD-OCT-1310nm','Manuscript_JBO_Inputs'); if ~isfolder(MJ), MJ = fullfile(L,'Manuscript_JBO_Inputs'); end
Ell.IE06en10 = [-3.1 -2.0 2.25 1.50]; Ell.IN06en10 = [-3.7 -2.2 2.5 2.5];
Kinds = {'RasterMB','RasterBM'}; Rows = {};
for kk = 1:2
    d = dir(fullfile(R, ['Inclusions_30-11-2026_' Kinds{kk}], '*', 'Results_Raster.mat'));
    for i = 1:numel(d)
        [~, n] = fileparts(d(i).folder); Q = load(fullfile(d(i).folder, d(i).name), 'Maps', 'Info');
        e = Ell.(n(1:8)); s0 = Q.Info.Source_mm;
        for dfn = ["noDF" "DF"]
            for est = ["PG" "TV"]
                q = Q.Maps.(dfn); a = roi(q.(est), q.x, q.y, e, s0);
                [g, why] = grade(a, Q.Info.SNR_med_dB);
                Rows(end+1, :) = {n, Kinds{kk}, n(1:8), Q.Info.Fscan.f_nominal_Hz, Q.Info.f_Hz, char(dfn), char(est), a.bg, a.EpBg, a.inc, a.contrast, a.CNR, ...
                    a.nbg, a.ninc, Q.Info.SNR_med_dB, Q.Info.Eps.ppm, Q.Info.TotalTime_s, g, why}; %#ok<SAGROW>
            end
        end
    end
end
T = cell2table(Rows, 'VariableNames', {'Run','Protocol','Phantom','f_nominal_Hz','f_fit_Hz','DF','Estimator','c_bg','Ep_bg_pct','c_inc','ratio','CNR', ...
    'n_bg','n_inc','SNR_med_dB','ClockMismatch_ppm','AcqTime_s','Grade','Reason'});
writetable(T, fullfile(R, 'Summary_Raster_Inclusions_30-11-2026.csv'));
writetable(T, fullfile(MJ, 'Raster_MB_BM_Inclusions_30-11_Measured.csv'));
disp(T(T.DF=="noDF" & T.Estimator=="TV", {'Run','f_fit_Hz','c_bg','Ep_bg_pct','c_inc','ratio','CNR','SNR_med_dB','ClockMismatch_ppm','AcqTime_s','Grade','Reason'}));

% ---- overview figures: one per protocol, 2D PG-TV noDF, ThesisView (rotated 180 deg)
for kk = 1:2
    d = dir(fullfile(R, ['Inclusions_30-11-2026_' Kinds{kk}], '*', 'Results_Raster.mat')); if isempty(d), continue, end
    nc = min(4, numel(d)); nr = ceil(numel(d)/nc);
    for rot = [false true]
        f = figure('Visible','off','Color','w','Position',[0 0 470*nc 430*nr]); tl = tiledlayout(f, nr, nc, 'TileSpacing','compact','Padding','compact');
        for i = 1:numel(d)
            [~, n] = fileparts(d(i).folder); Q = load(fullfile(d(i).folder, d(i).name), 'Maps', 'Info'); q = Q.Maps.noDF; e = Ell.(n(1:8));
            ax = nexttile(tl); smap(ax, q.x, q.y, q.TV, [2 10], e, Q.Info.Source_mm, rot);
            r = T(strcmp(T.Run, n) & T.DF=="noDF" & T.Estimator=="TV", :);
            title(ax, {strrep(n,'_',' '), sprintf('bg %.2f, inc %.2f m/s, ratio %.2f, CNR %.2f [%s]', r.c_bg, r.c_inc, r.ratio, r.CNR, r.Grade{1})}, 'FontSize', 10);
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb, 'Phase speed [m/s]');
        tag = 'GalvoFrame_NotRotated'; if rot, tag = 'ThesisView_Rotated180'; end
        exportgraphics(f, fullfile(R, ['Inclusions_30-11-2026_' Kinds{kk}], ['Overview_' Kinds{kk} '_2DPGTV_' tag '.png']), 'Resolution', 110);
        exportgraphics(f, fullfile(MJ, ['Fig_' Kinds{kk} '_Inclusions_30-11_Measured_' tag '.png']), 'Resolution', 150); close(f);
    end
end

function a = roi(E, x, y, e, src)
[X, Y] = meshgrid(x, y); r = ((X-e(1))/e(3)).^2 + ((Y-e(2))/e(4)).^2; v = isfinite(E); rs = hypot(X-src(1), Y-src(2));
in = v & r <= 1; bg = v & r >= 1.3^2 & rs <= 5; dA = (x(2)-x(1))*(y(2)-y(1));
a = struct('bg', median(E(bg)), 'EpBg', 100*std(E(bg))/mean(E(bg)), 'nbg', nnz(bg), 'inc', NaN, 'ninc', nnz(in), 'contrast', NaN, 'CNR', NaN, 'incArea', nnz(in)*dA);
if nnz(in)*dA >= 1.0
    a.inc = median(E(in)); a.contrast = a.inc/a.bg; a.CNR = abs(mean(E(bg)) - mean(E(in)))/sqrt((var(E(bg)) + var(E(in)))/2);
end
end
function [g, why] = grade(a, snr)
if isnan(a.inc), g = 'not usable'; why = sprintf('inclusion not measured (%.1f mm^2 valid)', a.incArea); return, end
if a.EpBg <= 25 && snr >= 10, g = 'usable'; why = sprintf('Ep_bg %.0f %%, SNR %.1f dB', a.EpBg, snr);
elseif a.EpBg <= 40, g = 'caveats'; why = sprintf('Ep_bg %.0f %%, SNR %.1f dB', a.EpBg, snr);
else, g = 'not usable'; why = sprintf('background too heterogeneous (Ep_bg %.0f %%)', a.EpBg); end
end
function smap(ax, x, y, E, CL, e, src, rot)
s = 1 - 2*rot; im = imagesc(ax, s*x, s*y, E); set(im, 'AlphaData', isfinite(E)); axis(ax, 'image', 'ij');
set(ax, 'Color', [.15 .15 .15], 'XLim', [-6.1 6.1], 'YLim', [-6.3 6.3], 'FontSize', 11); colormap(ax, turbo); clim(ax, CL);
t = linspace(0, 2*pi, 200); hold(ax, 'on'); plot(ax, s*(e(1)+e(3)*cos(t)), s*(e(2)+e(4)*sin(t)), 'w--', 'LineWidth', 1.6);
plot(ax, s*src(1), s*src(2), 'w+', 'MarkerSize', 10, 'LineWidth', 2); hold(ax, 'off'); xlabel(ax, 'x [mm]'); ylabel(ax, 'y [mm]');
end
