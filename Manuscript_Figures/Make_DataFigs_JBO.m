%% Make_DataFigs_JBO
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Data figures of the JBO manuscript (MATLAB version of the plots in
% make_figs.py, fig_concord.py, fig_disp.py and composites.py; the
% schematics stay in the Python scripts). Values are the ones in the
% manuscript tables; fig_sim_density and fig_slope_error read the set-B CSVs
% (background 1.5-5 mm for every protocol), fig_exp_dispersion the shadow-cleaning summary.
% Style: 7.0 in (double column) / 3.4 in (single), Helvetica 8-9 pt, bold
% panel labels, one colour per protocol, vector PDF (exportgraphics).
% Output: ../figures/<same names as before>.pdf
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
O = fullfile(here, '..', 'figures');
set(groot, 'DefaultFigureVisible', 'off', 'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica', ...
    'DefaultAxesFontSize', 8, 'DefaultAxesLineWidth', 0.6, 'DefaultLineLineWidth', 1.1, 'DefaultLineMarkerSize', 4.5, ...
    'DefaultAxesBox', 'on', 'DefaultAxesTickDir', 'in', 'DefaultLegendFontSize', 6.5, 'DefaultLegendBox', 'off');
% protocol colours (same in every figure)
C.mb1 = [0.00 0.45 0.70];   % MB 1D PG
C.mb2 = [0.80 0.47 0.65];   % MB 2D PG-TV
C.sbm = [0.00 0.62 0.45];   % SBM
C.bm  = [0.35 0.35 0.35];   % raster MB
C.exp = [0.84 0.37 0.00];   % experiment
C.sim = [0.50 0.50 0.50];   % simulation
C.c06 = [0.00 0.62 0.45]; C.c10 = [0.34 0.71 0.91];

%% fig_sim_density: accuracy / precision vs sampling density, 1515 Hz
dens = {'4/11','8/21','16/41','32/81'}; xi = 1:4;
IN = [jbo_paths('data') '/SD-OCT-1310nm/Manuscript_JBO_Inputs'];
SA = readtable(fullfile(IN, 'SimAll_Region1p5to5.csv'), 'TextType', 'string');      % every set-B row, background 1.5-5 mm
pick = @(m, pr, es, kn, pt) arrayfun(@(n) mean(SA{SA.Medium==m & SA.T_us==660 & SA.Protocol==pr & SA.Estimator==es & SA.Kernel==kn & SA.Pattern==n, {'Ea_bg','Ep_bg'}}, 1)', pt, 'UniformOutput', false);
for m = ["CYL10" "CYL06"]
    d.(m).mb1 = cell2mat(pick(m, "MB", "1D PG", "1.3 mm (stored)", [4 8 16 32]));
    d.(m).mb2 = cell2mat(pick(m, "MB", "2D PG-TV", "1.3 mm (stored)", [4 8 16 32]));
    d.(m).sbm = cell2mat(pick(m, "SBM", "2D PG-TV", "1.3 mm", [11 21 41 81]));
    d.(m).bm  = cell2mat(pick(m, "raster MB", "2D PG-TV", "1.3 mm (stored)", 50));
end
f = newfig(7.0, 4.4); tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); med = {'CYL10','CYL06'}; yl = {'E_a (%)','E_p (%)'}; p = 0;
for i = 1:2, for j = 1:2
    ax = nexttile(tl); p = p + 1; q = d.(med{j}); hold(ax, 'on');
    semilogy(ax, xi, q.mb1(i,:), 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', 'MB 1D PG');
    semilogy(ax, xi, q.mb2(i,:), 's-', 'Color', C.mb2, 'MarkerFaceColor', C.mb2, 'DisplayName', 'MB 2D PG-TV');
    semilogy(ax, xi, q.sbm(i,:), '^-', 'Color', C.sbm, 'MarkerFaceColor', C.sbm, 'DisplayName', 'SBM 2D PG-TV (1.3 mm)');
    yline(ax, q.bm(i), ':', 'Color', C.bm, 'LineWidth', 1.2, 'DisplayName', 'raster MB 2D PG-TV');
    set(ax, 'YScale', 'log', 'XTick', xi, 'XTickLabel', dens, 'XLim', [0.7 4.3]); grid(ax, 'on'); ax.GridAlpha = 0.15; ax.MinorGridAlpha = 0.05;
    ylabel(ax, yl{i}); if i == 2, xlabel(ax, 'MB meridians / SBM B-lines'); end
    title(ax, sprintf('%s, 1515 Hz', med{j}), 'FontWeight', 'normal', 'FontSize', 8); lab(ax, p);
    if p == 1, legend(ax, 'Location', 'northeast'); end
end, end
save_pdf(f, O, 'fig_sim_density');

%% fig_sbm_nyquist: SBM B-line sampling vs wavelength and precision vs frequency
fq = [1000 1250 1515 2000]; c06 = [3.95 4.15 4.33 4.60]; c10 = [6.58 6.84 7.06 7.40]; dy = 12/10;
K(1) = struct('k', '0.38', 'ls', ':', 'mk', 'o', 'Ea06', [0.50 1.47 5.59 71.45], 'Ea10', [0.04 0.13 0.29 0.68], 'Ep06', [5.58 11.93 25.49 111.58], 'Ep06_21', [0.68 0.51 0.40 0.64]);
K(2) = struct('k', '1.3',  'ls', '-', 'mk', 's', 'Ea06', [1.48 1.92 2.42 1.23], 'Ea10', [0.57 0.88 1.07 1.59], 'Ep06', [3.56 3.97 6.06 9.69],     'Ep06_21', [0.08 0.06 0.09 0.09]);
f = newfig(7.0, 2.7); tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
a1 = nexttile(tl); hold(a1, 'on'); a2 = nexttile(tl); hold(a2, 'on');
for k = 1:2
    semilogy(a1, c06./fq*1e3/dy, K(k).Ea06, [K(k).ls K(k).mk], 'Color', C.c06, 'DisplayName', ['CYL06, 11 B, ' K(k).k ' mm']);
    semilogy(a1, c10./fq*1e3/dy, K(k).Ea10, [K(k).ls K(k).mk], 'Color', C.c10, 'DisplayName', ['CYL10, 11 B, ' K(k).k ' mm']);
    semilogy(a2, fq, K(k).Ep06, [K(k).ls K(k).mk], 'Color', C.c06, 'DisplayName', ['CYL06, 11 B, ' K(k).k ' mm']);
    semilogy(a2, fq, K(k).Ep06_21, [K(k).ls K(k).mk], 'Color', [0.55 0.55 0.55], 'DisplayName', ['CYL06, 21 B, ' K(k).k ' mm']);
end
set([a1 a2], 'YScale', 'log'); grid(a1, 'on'); grid(a2, 'on'); [a1.GridAlpha, a2.GridAlpha] = deal(0.15);
xline(a1, 2, 'k--', 'HandleVisibility', 'off'); text(a1, 2.05, 20, {'Nyquist', '\lambda = 2\Deltay'}, 'FontSize', 7);
xlabel(a1, '\lambda/\Deltay (11 B-lines)'); ylabel(a1, 'E_a (%)'); legend(a1, 'Location', 'northeast'); lab(a1, 1);
xlabel(a2, 'Frequency (Hz)'); ylabel(a2, 'E_p (%)'); legend(a2, 'Location', 'northwest'); lab(a2, 2); xlim(a2, [900 2100]);
save_pdf(f, O, 'fig_sbm_nyquist');

%% fig_slope_error: dispersion slope error per estimator
pat = {'4/11','8/21','16/41','32/81'};
nm = {'MB 1D PG','MB 1D PG-TV','MB 2D PG','MB 2D PG-TV','SBM 2D PG','SBM 2D PG-TV'};
SL = readtable(fullfile(IN, 'SimAll_DispersionSlopes_Region1p5to5.csv'), 'TextType', 'string');
spec = {"MB","1D PG","1.3 mm (stored)",[4 8 16 32]; "MB","1D PG-TV","1.3 mm (stored)",[4 8 16 32]; "MB","2D PG","1.3 mm (stored)",[4 8 16 32]; ...
        "MB","2D PG-TV","1.3 mm (stored)",[4 8 16 32]; "SBM","2D PG","1.3 mm",[11 21 41 81]; "SBM","2D PG-TV","1.3 mm",[11 21 41 81]};
for m = ["CYL10" "CYL06"], for k = 1:6, for i = 1:4
    q = SL(SL.Medium==m & SL.Protocol==spec{k,1} & SL.Estimator==spec{k,2} & SL.Kernel==spec{k,3} & SL.Pattern==spec{k,4}(i), :);
    se.(m)(k,i) = q.slope_error_pct(1);
end, end, end
cols = [C.mb1; lighten(C.mb1); C.mb2; lighten(C.mb2); C.sbm; lighten(C.sbm)]; slope = struct('CYL10', 0.809, 'CYL06', 0.643);
f = newfig(7.0, 2.8); tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); med = {'CYL10','CYL06'};
for j = 1:2
    ax = nexttile(tl); hold(ax, 'on'); v = se.(med{j}); w = 0.13;
    for k = 1:6
        bar(ax, (1:4) + (k-3.5)*w, min(max(v(k,:), -30), 40), w, 'FaceColor', cols(k,:), 'EdgeColor', 'none', 'DisplayName', nm{k});
        for i = 1:4, if abs(v(k,i)) > 40, text(ax, i + (k-3.5)*w, 38, sprintf('%.0f', v(k,i)), 'Rotation', 90, 'FontSize', 6, 'HorizontalAlignment', 'right'); end, end
    end
    yline(ax, 0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off'); set(ax, 'XTick', 1:4, 'XTickLabel', pat, 'YLim', [-30 40], 'XLim', [0.4 4.6]); grid(ax, 'on'); ax.GridAlpha = 0.15; ax.XGrid = 'off';
    xlabel(ax, 'MB meridians / SBM B-lines'); title(ax, sprintf('%s (input slope %.3f m s^{-1} kHz^{-1})', med{j}, slope.(med{j})), 'FontWeight', 'normal', 'FontSize', 8); lab(ax, j);
    if j == 1, ylabel(ax, 'Slope error (%)'); else, legend(ax, 'NumColumns', 2, 'Location', 'northeast'); end
end
save_pdf(f, O, 'fig_slope_error');

%% fig_exp_vs_sim: SS-OCT experiment vs simulation
per = [220 260 280 285 300 320 340]; fx = 1e3./per;
e1 = [10.13 10.60 10.16 10.02 9.69 9.40 9.25]; s1 = [10.67 10.44 10.67 10.55 10.55 10.52 10.55];
e2 = [10.33 10.39 9.96 9.84 9.50 9.19 9.04];   s2 = [10.73 10.50 10.76 10.68 10.66 10.64 10.67];
f = newfig(7.0, 2.5); tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); [~, o] = sort(fx);
plot(ax, fx(o), e1(o), 'o', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'DisplayName', 'exp. 1D PG'); plot(ax, fx(o), s1(o), 'o--', 'Color', C.exp, 'MarkerFaceColor', 'w', 'DisplayName', 'sim. 1D PG');
plot(ax, fx(o), e2(o), 's', 'Color', C.mb2, 'MarkerFaceColor', C.mb2, 'DisplayName', 'exp. 2D PG-TV'); plot(ax, fx(o), s2(o), 's--', 'Color', C.mb2, 'MarkerFaceColor', 'w', 'DisplayName', 'sim. 2D PG-TV');
yline(ax, 10.54, 'k:', 'HandleVisibility', 'off'); xlabel(ax, 'f_{exc} (kHz)'); ylabel(ax, 'Median speed (m/s)'); legend(ax, 'Location', 'southwest'); fin(ax, 1);
title(ax, 'Sweep, 8 mer. (285 \mus: 16)', 'FontWeight', 'normal', 'FontSize', 8);
ax = nexttile(tl); hold(ax, 'on'); m3 = [4 16 32];
errorbar(ax, m3, [9.79 10.02 10.06], [0.04 0.02 0.04], 'o-', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'CapSize', 3, 'DisplayName', 'exp. 1D PG');
errorbar(ax, m3, [9.64 9.84 9.92], [0.05 0.04 0.05], 's-', 'Color', C.mb2, 'MarkerFaceColor', C.mb2, 'CapSize', 3, 'DisplayName', 'exp. 2D PG-TV');
plot(ax, m3, [10.45 10.55 10.55], 'o--', 'Color', C.exp, 'MarkerFaceColor', 'w', 'DisplayName', 'sim. 1D PG'); plot(ax, m3, [10.11 10.68 10.71], 's--', 'Color', C.mb2, 'MarkerFaceColor', 'w', 'DisplayName', 'sim. 2D PG-TV');
set(ax, 'XScale', 'log', 'XTick', m3, 'XLim', [3.3 38]); xlabel(ax, 'Meridians'); legend(ax, 'Location', 'southeast'); fin(ax, 2); title(ax, '285 \mus (3.51 kHz)', 'FontWeight', 'normal', 'FontSize', 8);
ax = nexttile(tl); hold(ax, 'on'); m4 = [4 8 16 32];
errorbar(ax, m4, [11.29 11.06 11.15 10.94], [0.17 0.05 0.08 0.03], 'o-', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'CapSize', 3);
errorbar(ax, m4, [10.98 11.10 11.07 10.85], [0.24 0.09 0.14 0.03], 's-', 'Color', C.mb2, 'MarkerFaceColor', C.mb2, 'CapSize', 3);
plot(ax, m4, [10.27 10.51 10.59 10.62], 'o--', 'Color', C.exp, 'MarkerFaceColor', 'w'); plot(ax, m4, [10.25 10.75 10.82 10.85], 's--', 'Color', C.mb2, 'MarkerFaceColor', 'w');
set(ax, 'XScale', 'log', 'XTick', m4, 'XLim', [3.3 38]); xlabel(ax, 'Meridians'); fin(ax, 3); title(ax, '500 \mus (2 kHz)', 'FontWeight', 'normal', 'FontSize', 8);
save_pdf(f, O, 'fig_exp_vs_sim');

%% fig_acq_time (single column)
f = newfig(3.4, 2.5); ax = axes(f); hold(ax, 'on');
plot(ax, xi, [4 8 16 32], 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', 'MB (1 s per meridian)');
plot(ax, xi, [3.9 7.4 14.4 28.3], '^-', 'Color', C.sbm, 'MarkerFaceColor', C.sbm, 'DisplayName', 'SBM (1515 Hz)');
yline(ax, 25, ':', 'Color', C.bm, 'LineWidth', 1.2, 'DisplayName', 'raster MB 50 \times 50');
set(ax, 'XTick', xi, 'XTickLabel', dens, 'XLim', [0.7 4.3]); xlabel(ax, 'MB meridians / SBM B-lines'); ylabel(ax, 'Acquisition time (s)'); legend(ax, 'Location', 'northwest'); grid(ax, 'on'); ax.GridAlpha = 0.15;
save_pdf(f, O, 'fig_acq_time');

%% fig_concordance: level and structure of experiment vs simulation
T = [220 260 280 285 300 320 340 500]; fk = 1e3./T;
E1 = [10.13 10.60 10.16 10.02 9.69 9.40 9.25 11.06]; S1 = [10.67 10.44 10.67 10.55 10.55 10.52 10.55 10.51];
E2 = [10.33 10.39 9.96 9.84 9.50 9.19 9.04 11.10]; S2 = [10.73 10.50 10.76 10.68 10.66 10.64 10.67 10.75]; [fk, o] = sort(fk);
f = newfig(7.0, 2.5); tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); patch(ax, [1.7 4.8 4.8 1.7], [-5 -5 5 5], [0.92 0.92 0.92], 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(ax, [3.3 3.4 3.4 3.3], [-12 -12 8 8], [1 0.8 0.5], 'EdgeColor', 'none', 'FaceAlpha', 0.6, 'HandleVisibility', 'off'); text(ax, 3.35, 6.3, {'contact','resonance'}, 'FontSize', 6, 'HorizontalAlignment', 'center');
plot(ax, fk, 100*(E1(o)./S1(o) - 1), 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', '1D PG');
plot(ax, fk, 100*(E2(o)./S2(o) - 1), 's-', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'DisplayName', '2D PG-TV');
yline(ax, 0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off'); text(ax, 2.05, -1.5, 'f_{eff} = 0.90 f_{exc}', 'FontSize', 6);
xlabel(ax, 'Drive frequency (kHz)'); ylabel(ax, '\Delta = exp/sim - 1 (%)'); legend(ax, 'Location', 'southwest'); xlim(ax, [1.8 4.8]); ylim(ax, [-12 8]); fin(ax, 1);
title(ax, 'Level: SS-OCT sweep', 'FontWeight', 'normal', 'FontSize', 8);
Sx = {{[4 16 32], [9.79 10.02 10.06], [10.45 10.55 10.55], [9.64 9.84 9.92], [10.11 10.68 10.71], 'Structure: 285 \mus'}, ...
      {[4 8 16 32], [11.29 11.06 11.15 10.94], [10.27 10.51 10.59 10.62], [10.98 11.10 11.07 10.85], [10.25 10.75 10.82 10.85], 'Structure: 500 \mus'}};
for k = 1:2
    ax = nexttile(tl); hold(ax, 'on'); q = Sx{k}; m = q{1}; rel = @(y) 100*(y/y(end) - 1);
    plot(ax, m, rel(q{2}), 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', '1D PG exp');
    plot(ax, m, rel(q{3}), 'o--', 'Color', C.mb1, 'MarkerFaceColor', 'w', 'DisplayName', '1D PG sim');
    plot(ax, m, rel(q{4}), 's-', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'DisplayName', '2D PG-TV exp');
    plot(ax, m, rel(q{5}), 's--', 'Color', C.exp, 'MarkerFaceColor', 'w', 'DisplayName', '2D PG-TV sim');
    yline(ax, 0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off'); set(ax, 'XScale', 'log', 'XTick', m, 'XLim', [3.3 38]);
    xlabel(ax, 'Meridians'); ylabel(ax, 'Speed rel. to 32 mer (%)'); title(ax, q{6}, 'FontWeight', 'normal', 'FontSize', 8); fin(ax, k + 1);
    if k == 1, legend(ax, 'Location', 'southeast'); end
end
save_pdf(f, O, 'fig_concordance');

%% fig_exp_dispersion: measured dispersion at f_exc and relabelled at f_eff
A = readtable(fullfile([jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'], ...
    '2026-11-25_MB_Multimeridian_Experiments/Results/Summary/ShadowCleaning_BeforeAfter_Agg.csv'));
feff = containers.Map([220 260 280 285 300 320 340 500], [4719 3670 3491 3451 3314 3137 2973 1792]);
pts = [220 8; 260 8; 280 8; 285 16; 300 8; 320 8; 340 8; 500 8];
sim2 = containers.Map([220 260 280 285 300 320 340 500], [10.73 10.50 10.76 10.68 10.66 10.64 10.67 10.75]);
f = newfig(7.0, 2.8); tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); key = {'c_PG1D_after', 'c_PG2D_TV_DF_after'}; lb = {'1D PG', '2D PG-TV + DF'}; mk = 'os'; cl = [C.exp; C.mb2];
for j = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    for k = 1:2
        fq = 1e3./pts(:,1); c = arrayfun(@(i) A.(key{k})(A.Period_us == pts(i,1) & A.Meridians == pts(i,2)), 1:size(pts,1))';
        fe = arrayfun(@(p) feff(p), pts(:,1))/1e3; if j == 2, c = c.*fe./fq; fq = fe; end
        plot(ax, fq, c, mk(k), 'Color', cl(k,:), 'MarkerFaceColor', cl(k,:), 'DisplayName', lb{k});
        sel = ismember(pts(:,1), [260 280 300 320 340]); pp = polyfit(fq(sel), c(sel), 1); xx = linspace(2.8, 4.0, 10);
        plot(ax, xx, polyval(pp, xx), '-', 'Color', cl(k,:), 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    fs = sort(1e3./pts(:,1)); plot(ax, fs, arrayfun(@(v) sim2(round(1e3/v)), fs), '--', 'Color', C.sim, 'DisplayName', 'sim. 2D PG-TV (non-dispersive)');
    yline(ax, 10.54, 'k:', 'DisplayName', 'c_R (quasi-static)'); fin(ax, j);
    if j == 1, xlabel(ax, 'f_{exc} (kHz)'); ylabel(ax, 'Median speed (m/s)'); legend(ax, 'Location', 'southwest'); title(ax, 'Labelled at f_{exc}', 'FontWeight', 'normal', 'FontSize', 8);
    else, xlabel(ax, 'f_{eff} (kHz)'); title(ax, 'Relabelled at f_{eff}', 'FontWeight', 'normal', 'FontSize', 8); end
end
linkaxes(tl.Children, 'y'); save_pdf(f, O, 'fig_exp_dispersion');

%% figc_spectral: spectral response
per = [220 240 260 280 285 300 320 340 500]; fexc = 1e3./per;
fpk = [5042 3455 3410 3369 3369 3292 3178 3029 NaN]/1e3; fef = [4719 4115 3670 3491 3451 3314 3137 2973 1792]/1e3;
amp = [0.63 0.15 0.84 1.73 2.06 2.45 3.18 3.71 8.00]; snr = [27.7 18.9 26.6 29.7 27.4 27.4 24.6 25.5 20.7]; fit = [97 16 99 100 97 100 100 100 94];
f = newfig(7.0, 2.4); tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); patch(ax, [1.7 4.8 4.8 1.7], [3.3 3.3 3.4 3.4], [1 0.8 0.5], 'EdgeColor', 'none', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
plot(ax, [1.7 4.8], [1.7 4.8], 'k--', 'LineWidth', 0.7, 'DisplayName', 'identity'); plot(ax, fexc, fpk, 'o', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', 'spectral peak');
plot(ax, fexc, fef, 's', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'DisplayName', 'f_{eff}, Eq. (14)'); xlabel(ax, 'f_{exc} (kHz)'); ylabel(ax, 'Frequency (kHz)'); legend(ax, 'Location', 'northwest'); fin(ax, 1);
axis(ax, [1.7 4.8 1.7 5.2]);
ax = nexttile(tl); semilogy(ax, fexc, amp, 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1); xlabel(ax, 'f_{exc} (kHz)'); ylabel(ax, 'Far-field amplitude (\mum)'); fin(ax, 2);
text(ax, fexc(2) + 0.08, amp(2), '\leftarrow 240 \mus notch', 'FontSize', 6);
ax = nexttile(tl); hold(ax, 'on'); plot(ax, fexc, snr, 'o-', 'Color', C.mb1, 'MarkerFaceColor', C.mb1, 'DisplayName', 'in-band SNR (dB)');
plot(ax, fexc, fit, 's-', 'Color', C.exp, 'MarkerFaceColor', C.exp, 'DisplayName', '1D fit acceptance (%)'); xlabel(ax, 'f_{exc} (kHz)'); legend(ax, 'Location', 'southeast'); fin(ax, 3);
save_pdf(f, O, 'figc_spectral');

%% figc_gelatin: gelatin reference (single column)
fr = [400 600 800 1000 1250 1500]; fs = [1000 1250 1515 2000];
f = newfig(3.4, 2.5); ax = axes(f); hold(ax, 'on');
errorbar(ax, fr, [3.24 3.52 3.76 3.96 4.18 4.29], [0.02 0.01 0 0.02 0.03 0.03], 'o', 'Color', C.c06, 'MarkerFaceColor', C.c06, 'CapSize', 3, 'DisplayName', '6 % measured');
errorbar(ax, fr, [5.77 5.98 6.22 6.47 6.77 7.29], [0.03 0.04 0.02 0.03 0.01 0.07], 's', 'Color', C.c10, 'MarkerFaceColor', C.c10, 'CapSize', 3, 'DisplayName', '10 % measured');
plot(ax, fs, [3.95 4.15 4.33 4.60], '^--', 'Color', C.c06, 'MarkerFaceColor', 'w', 'DisplayName', '6 % simulated input');
plot(ax, fs, [6.58 6.84 7.06 7.40], 'v--', 'Color', C.c10, 'MarkerFaceColor', 'w', 'DisplayName', '10 % simulated input');
xlabel(ax, 'Frequency (Hz)'); ylabel(ax, 'Rayleigh speed (m/s)'); legend(ax, 'Location', 'east'); grid(ax, 'on'); ax.GridAlpha = 0.15; xlim(ax, [300 2100]);
save_pdf(f, O, 'figc_gelatin');
fprintf('data figures written to %s\n', O);

%% helpers
function f = newfig(wIn, hIn)
f = figure('Color', 'w', 'Units', 'inches', 'Position', [0 0 wIn hIn], 'PaperUnits', 'inches', 'PaperSize', [wIn hIn]);
end
function lab(ax, k)
text(ax, -0.02, 1.0, sprintf('(%s)', char('a' + k - 1)), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 9, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
end
function fin(ax, k)
grid(ax, 'on'); ax.GridAlpha = 0.15; lab(ax, k);
end
function c = lighten(c)
c = c + (1 - c)*0.5;
end
function save_pdf(f, O, name)
exportgraphics(f, fullfile(O, [name '.pdf']), 'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(f, fullfile(O, 'png_preview', [name '.png']), 'Resolution', 300, 'BackgroundColor', 'white'); close(f);
end
