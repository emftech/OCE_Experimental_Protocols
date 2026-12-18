%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 25-11-2026
%
% Analyze_Experiments_25_11_2026
%
% Summary of the 25-11-2026 acquisitions (0.65 mm needle, 12 x 12 mm,
% QH 3 cycles, 1 Vpp) processed by Process_Experiments_25_11_2026.m.
% Writes Results/Experiments_25-11-2026/Summary/:
%   Summary_25_11.csv/.mat  one row per acquisition (all 4 estimators, no DF / DF)
%   Agg_25_11.csv           mean +- std over repetitions per period x meridians
%   Sweep_Metrics           220-340 us sweep (8 meridians): quality + speeds vs f
%   Sweep_SpeedVsDistance   c(r) of the 1D PG per period (8 meridians)
%   Meridians_<period>      speed and precision vs number of meridians
% Works on whatever is finished (incomplete acquisitions are skipped).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Root = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];
addpath(fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Scripts'));   % Grade_25_11_2026
ResDir = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Results');
OutDir = fullfile(ResDir, 'Summary');
if ~exist(OutDir, 'dir'), mkdir(OutDir); end
addpath(genpath(fullfile(Root, 'Codes')));
Rnf = 1.5; c_ref = 10.54; R2min = 0.70; rEdges = 0:0.5:7;
est = {'PG1D', 'PG1D_TV', 'PG2D', 'PG2D_TV'};
estLbl = {'1D PG', '1D PG-TV', '2D PG', '2D PG-TV'};

d = dir(fullfile(ResDir, '*', 'PC_QH_*'));   % Results/<grade>/<experiment> (Grade_25_11_2026)
d = d([d.isdir] & arrayfun(@(x) isfile(fullfile(x.folder, x.name, 'Results_MMB.mat')), d)');
n = numel(d);
names = {d.name}';
[Period_us, Meridians, Rep, f_exc, f_peak, PeakClear, SNR_dB, Amp_nm, ValidFrac, c_kf, c_cyl, Coh, OutE] = deal(nan(n, 1));
[cMed, cMedDF, Ep, EpDF, nPx] = deal(nan(n, 4));
cr = nan(n, numel(rEdges)-1);

for i = 1:n
    tok = regexp(names{i}, 'QH_(\d+)us_.*_OCE_(\d+)_30_.*_r(\d+)$', 'tokens', 'once');
    Period_us(i) = str2double(tok{1}); Meridians(i) = str2double(tok{2}); Rep(i) = str2double(tok{3});
    S = load(fullfile(ResDir, Grade_25_11_2026(names{i}), names{i}, 'Results_MMB.mat'), 'Info', 'DFInfo', 'Stats', 'StatsDF', 'Res');
    I = S.Info;
    f_exc(i) = I.f_exc; f_peak(i) = I.Band.f_peak; PeakClear(i) = I.Band.PeakIsClear;
    fr = I.Spectrum_f(:); P = I.Spectrum_PdB(:);
    [~, k0] = min(abs(fr - I.f_exc));
    SNR_dB(i) = max(P(max(k0-1,1):min(k0+1,end))) - median(P(fr >= 1.6*I.f_exc & fr <= 3*I.f_exc));
    c_kf(i) = S.DFInfo.c_kf_mps; c_cyl(i) = I.Source.c_Centered_mps; Coh(i) = I.Source.Coherence;
    if isfield(S.DFInfo, 'OutwardEnergyFraction'), OutE(i) = median(S.DFInfo.OutwardEnergyFraction(:), 'omitnan'); end
    cMed(i, :) = S.Stats.Median'; cMedDF(i, :) = S.StatsDF.Median';
    Ep(i, :) = S.Stats.Ep'; EpDF(i, :) = S.StatsDF.Ep'; nPx(i, :) = S.Stats.ValidPx';
    G = S.Res.Geom; P1 = S.Res.PG1D;
    r = hypot(G.X_mm - I.Source_mm(1), G.Y_mm - I.Source_mm(2));
    c = P1.Speed_Meridian; R2 = P1.R2_Meridian;
    ok = isfinite(c) & R2 >= R2min & c > 0.5 & c < 40;
    for b = 1:numel(rEdges)-1
        m = ok & r >= rEdges(b) & r < rEdges(b+1);
        if nnz(m) >= 3, cr(i, b) = median(c(m)); end
    end
    ff = r >= Rnf & isfinite(R2);
    ValidFrac(i) = mean(R2(ff) >= R2min);
    Amp_nm(i) = median(P1.Amp_Meridian(ff), 'omitnan') / (2*pi*f_exc(i)) * 1e6;
end
rMid = rEdges(1:end-1) + diff(rEdges)/2;

T = table(names, Period_us, round(1e3./Period_us, 3), Meridians, Rep, round(f_peak), PeakClear, round(SNR_dB, 1), ...
    round(Amp_nm, 1), round(100*ValidFrac), round(c_kf, 2), round(c_cyl, 2), round(Coh, 2), ...
    'VariableNames', {'Experiment', 'Period_us', 'f_kHz', 'Meridians', 'Rep', 'f_peak_Hz', 'PeakClear', 'SNR_dB', ...
    'Amp_nm', 'ValidPct1D', 'c_kf', 'c_cyl', 'Coherence'});
for e = 1:4
    T.(['c_' est{e}]) = round(cMed(:, e), 2);
    T.(['c_' est{e} '_DF']) = round(cMedDF(:, e), 2);
    T.(['Ep_' est{e}]) = round(Ep(:, e), 1);
    T.(['Ep_' est{e} '_DF']) = round(EpDF(:, e), 1);
end
T = sortrows(T, {'Meridians', 'Period_us', 'Rep'});
writetable(T, fullfile(OutDir, 'Summary_25_11.csv'));

% aggregate over repetitions
[G, gP, gM] = findgroups(Period_us, Meridians);
mfun = @(x) mean(x, 'omitnan'); sfun = @(x) std(x, 0, 'omitnan');
Agg = table(gP, gM, splitapply(@numel, Rep, G), 'VariableNames', {'Period_us', 'Meridians', 'nRep'});
Agg.SNR_dB = round(splitapply(mfun, SNR_dB, G), 1);
Agg.ValidPct1D = round(100*splitapply(mfun, ValidFrac, G));
Agg.c_kf = round(splitapply(mfun, c_kf, G), 2);
for e = 1:4
    for df = 0:1
        if df, X = cMedDF(:, e); E = EpDF(:, e); sfx = '_DF'; else, X = cMed(:, e); E = Ep(:, e); sfx = ''; end
        Agg.(['c_' est{e} sfx]) = round(splitapply(mfun, X, G), 2);
        Agg.(['sd_' est{e} sfx]) = round(splitapply(sfun, X, G), 2);
        Agg.(['Ep_' est{e} sfx]) = round(splitapply(mfun, E, G), 1);
    end
end
writetable(Agg, fullfile(OutDir, 'Agg_25_11.csv'));
save(fullfile(OutDir, 'Summary_25_11.mat'), 'T', 'Agg', 'cr', 'rMid', 'names', 'Period_us', 'Meridians', 'Rep', ...
    'cMed', 'cMedDF', 'Ep', 'EpDF', 'SNR_dB', 'ValidFrac', 'c_kf', 'Rnf', 'c_ref');

%% Sweep (8 meridians, 220-340 us)
sw = Meridians == 8 & Period_us < 400;
if any(sw)
    ps = unique(Period_us(sw))';
    fk = 1e3 ./ ps;
    agg = @(x) arrayfun(@(p) mean(x(sw & Period_us == p), 'omitnan'), ps);
    sdv = @(x) arrayfun(@(p) std(x(sw & Period_us == p), 'omitnan'), ps);
    fig = figure('Color', 'w', 'Position', [50 50 1500 820], 'Visible', 'off');
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
    nexttile; plot(fk, agg(SNR_dB), '-o', 'LineWidth', 1.5); grid on; xlabel('f_{exc} (kHz)'); title('Spectral SNR at f_{exc} (dB)');
    hold on; scatter(1e3./Period_us(sw), SNR_dB(sw), 20, 'k'); xlim([2.8 4.7]);
    nexttile; plot(fk, 100*agg(ValidFrac), '-o', 'LineWidth', 1.5); grid on; xlabel('f_{exc} (kHz)'); title('1D fit R^2 \geq 0.7, far field (%)'); xlim([2.8 4.7]);
    nexttile; hold on; grid on;
    for e = [1 4]
        errorbar(fk, agg(Ep(:, e)), sdv(Ep(:, e)), '-o', 'LineWidth', 1.5, 'DisplayName', estLbl{e});
    end
    xlabel('f_{exc} (kHz)'); title('Precision E_p (%), no DF'); legend('Location', 'best'); xlim([2.8 4.7]);
    for df = 0:1
        nexttile; hold on; grid on;
        for e = 1:4
            if df, X = cMedDF(:, e); else, X = cMed(:, e); end
            errorbar(fk, agg(X), sdv(X), '-o', 'LineWidth', 1.4, 'DisplayName', estLbl{e});
        end
        plot(fk, agg(c_kf), 'k--s', 'DisplayName', 'k-f peak');
        yline(c_ref, ':', 'c_R = 10.54', 'HandleVisibility', 'off');
        xlabel('f_{exc} (kHz)'); ylabel('Median speed (m/s)'); xlim([2.8 4.7]); ylim([0 25]);
        if df, title('Speed vs frequency, DF (mean \pm sd over r1-r3)'); else, title('Speed vs frequency, no DF (mean \pm sd over r1-r3)'); end
        if ~df, legend('Location', 'best'); end
    end
    nexttile; hold on; grid on;
    plot(fk, agg(Amp_nm), '-o', 'LineWidth', 1.5); xlabel('f_{exc} (kHz)'); title('Wave amplitude, far field (nm)'); xlim([2.8 4.7]);
    title(tl, '25-11-2026 frequency sweep, 8 meridians, 12 x 12 mm, 0.65 mm needle, 1 Vpp');
    MMB_SaveFigure(fig, fullfile(OutDir, 'Sweep_Metrics'));

    fig = figure('Color', 'w', 'Position', [50 50 1100 520], 'Visible', 'off'); hold on; grid on; box on;
    cl = turbo(numel(ps) + 1);
    for j = 1:numel(ps)
        prof = mean(cr(sw & Period_us == ps(j), :), 1, 'omitnan');
        plot(rMid, prof, '-o', 'Color', cl(j, :), 'LineWidth', 1.5, 'MarkerFaceColor', cl(j, :), ...
            'DisplayName', sprintf('%d \\mus (%.2f kHz)', ps(j), 1e3/ps(j)));
    end
    yline(c_ref, 'k--', 'c_R'); xline(Rnf, ':', 'R_{nf}');
    xlabel('Distance from needle tip (mm)'); ylabel('1D PG speed (m/s)'); ylim([0 25]); xlim([0 7]);
    legend('Location', 'eastoutside'); title('Speed vs distance from the needle, 8 meridians (mean of r1-r3, no DF)');
    MMB_SaveFigure(fig, fullfile(OutDir, 'Sweep_SpeedVsDistance'));
end

%% Meridian count per period
for p = [285 500 220]
    sel = Period_us == p & Meridians >= 2;
    ms = unique(Meridians(sel))';
    if numel(ms) < 2, continue; end
    fig = figure('Color', 'w', 'Position', [50 50 1500 480], 'Visible', 'off');
    tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
    for df = 0:1
        nexttile; hold on; grid on;
        for e = 1:4
            if df, X = cMedDF(:, e); else, X = cMed(:, e); end
            mu = arrayfun(@(m) mean(X(sel & Meridians == m), 'omitnan'), ms);
            sd = arrayfun(@(m) std(X(sel & Meridians == m), 'omitnan'), ms);
            errorbar(ms, mu, sd, '-o', 'LineWidth', 1.4, 'DisplayName', estLbl{e});
        end
        yline(c_ref, 'k:', 'c_R');
        set(gca, 'XScale', 'log', 'XTick', ms); xlabel('Number of meridians'); ylabel('Median speed (m/s)'); ylim([0 25]);
        if df, title('DF'); else, title('No DF'); legend('Location', 'best'); end
    end
    nexttile; hold on; grid on;
    for e = 1:4
        mu = arrayfun(@(m) mean(Ep(sel & Meridians == m, e), 'omitnan'), ms);
        plot(ms, mu, '-o', 'LineWidth', 1.4, 'DisplayName', estLbl{e});
    end
    set(gca, 'XScale', 'log', 'XTick', ms); xlabel('Number of meridians'); title('Precision E_p (%), no DF');
    title(tl, sprintf('%d \\mus (%.2f kHz): effect of the number of meridians (mean \\pm sd over repetitions)', p, 1e3/p));
    MMB_SaveFigure(fig, fullfile(OutDir, sprintf('Meridians_%dus', p)));
end
close all;
disp(Agg(:, {'Period_us', 'Meridians', 'nRep', 'SNR_dB', 'ValidPct1D', 'c_kf', 'c_PG1D', 'sd_PG1D', 'Ep_PG1D', ...
    'c_PG2D_TV', 'sd_PG2D_TV', 'Ep_PG2D_TV', 'c_PG2D_TV_DF', 'Ep_PG2D_TV_DF'}));
