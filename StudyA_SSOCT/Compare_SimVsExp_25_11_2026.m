%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 25-11-2026
%
% Compare_SimVsExp_25_11_2026
%
% Experiments of 25-11-2026 (Agg_25_11.csv, mean +- sd over repetitions)
% against the experiment-matched simulations, 12 x 12 mm, 0.65 mm needle
% (OCE_AcquisitionProtocols_Simulator/Results/Experiment_Matched_12x12mm/
% FWHM_0p65_mm/Summary_MB/MB_Summary_All.xlsx, far field), for 1D PG and
% 2D PG-TV (no DF). Writes Summary/SimVsExp_Sweep, SimVsExp_Meridians and
% SimVsExp_Table.csv.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Root = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];
addpath(genpath(fullfile(Root, 'Codes')));
OutDir = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments', 'Results', 'Summary');
SimFile = [[jbo_paths('sim_results') '/'] ...
    'Experiment_Matched_12x12mm/FWHM_0p65_mm/Summary_MB/MB_Summary_All.xlsx'];
A = readtable(fullfile(OutDir, 'Agg_25_11.csv'));
Sm = readtable(SimFile);
c_ref = 10.54;
simv = @(p, m, e) Sm.Far_mean(Sm.Period_us == p & Sm.Pattern == m & strcmp(Sm.Estimator, e));
ests = {'PG1D', '1DPG', '1D PG'; 'PG2D_TV', '2DPG_TV', '2D PG-TV'};

% table
rows = {};
for i = 1:height(A)
    for e = 1:2
        s = simv(A.Period_us(i), A.Meridians(i), ests{e, 2});
        if isempty(s), s = NaN; end
        ce = A.(['c_' ests{e, 1}])(i);
        rows(end+1, :) = {A.Period_us(i), A.Meridians(i), ests{e, 3}, ce, A.(['sd_' ests{e, 1}])(i), ...
            A.(['Ep_' ests{e, 1}])(i), s, 100*(ce - s)/s}; %#ok<SAGROW>
    end
end
Tc = cell2table(rows, 'VariableNames', {'Period_us', 'Meridians', 'Estimator', 'c_exp', 'sd_exp', 'Ep_exp', 'c_sim', 'Diff_pct'});
writetable(Tc, fullfile(OutDir, 'SimVsExp_Table.csv'));

% sweep (8 meridians) + 285 us at 16 meridians (8-mer to be re-acquired)
fig = figure('Color', 'w', 'Position', [50 50 1300 500], 'Visible', 'off');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for e = 1:2
    nexttile; hold on; grid on; box on;
    sw = A(A.Meridians == 8 & A.Period_us < 400, :);
    f = 1e3 ./ sw.Period_us;
    errorbar(f, sw.(['c_' ests{e, 1}]), sw.(['sd_' ests{e, 1}]), 'o-', 'LineWidth', 1.6, 'DisplayName', 'Experiment 25-11, 8 mer');
    a16 = A(A.Meridians == 16 & A.Period_us == 285, :);
    errorbar(1e3/285, a16.(['c_' ests{e, 1}]), a16.(['sd_' ests{e, 1}]), 's', 'LineWidth', 1.6, 'MarkerSize', 9, ...
        'DisplayName', 'Experiment 285 \mus, 16 mer');
    ps = unique(Sm.Period_us(Sm.Pattern == 8 & Sm.Period_us < 400))';
    plot(1e3 ./ ps, arrayfun(@(p) simv(p, 8, ests{e, 2}), ps), 'k--d', 'LineWidth', 1.4, 'DisplayName', 'Simulation 0.65 mm, 8 mer');
    yline(c_ref, ':', 'c_R = 10.54', 'HandleVisibility', 'off');
    xlabel('f_{exc} (kHz)'); ylabel('Median speed (m/s)'); ylim([4 14]); xlim([2.8 4.7]);
    title(sprintf('%s, no DF', ests{e, 3}));
    if e == 1, legend('Location', 'southwest'); end
end
title(tl, 'Frequency sweep: experiment (mean \pm sd over r1-r3) vs simulation (non-dispersive medium, c = 10.54 m/s)');
MMB_SaveFigure(fig, fullfile(OutDir, 'SimVsExp_Sweep'));

% meridian count
fig = figure('Color', 'w', 'Position', [50 50 1500 480], 'Visible', 'off');
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
for p = [285 500 220]
    nexttile; hold on; grid on; box on;
    for e = 1:2
        ae = A(A.Period_us == p & A.Meridians >= 4, :);
        errorbar(ae.Meridians, ae.(['c_' ests{e, 1}]), ae.(['sd_' ests{e, 1}]), 'o-', 'LineWidth', 1.6, ...
            'DisplayName', ['Exp ' ests{e, 3}]);
        ms = [4 8 16 32];
        plot(ms, arrayfun(@(m) simv(p, m, ests{e, 2}), ms), '--d', 'LineWidth', 1.3, 'DisplayName', ['Sim ' ests{e, 3}]);
    end
    yline(c_ref, 'k:', 'HandleVisibility', 'off');
    set(gca, 'XScale', 'log', 'XTick', [4 8 16 32]); xlim([3 40]); ylim([8 13]);
    xlabel('Number of meridians'); ylabel('Median speed (m/s)');
    title(sprintf('%d \\mus (%.2f kHz)', p, 1e3/p));
    if p == 285, legend('Location', 'southeast'); end
end
title(tl, 'Speed vs number of meridians: experiment 25-11 (no DF, mean \pm sd) vs simulation (0.65 mm needle, 12 x 12 mm)');
MMB_SaveFigure(fig, fullfile(OutDir, 'SimVsExp_Meridians'));
close all;
disp(Tc);
