%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 26-11-2026
%
% Compare_ShadowCleaning_25_11_2026
%
% Speeds before / after the needle-shadow cleaning
% (Clean_NeedleShadow_25_11_2026). Run Analyze_Experiments_25_11_2026 on
% the cleaned results first; the previous summary is kept in
% Results/Summary/Before_Shadow_Cleaning/.
% Writes Results/Summary/:
%   ShadowCleaning_BeforeAfter.csv      one row per run: medians, Ep and
%                                       valid pixels of the 4 estimators,
%                                       no DF / DF, before, after, change
%   ShadowCleaning_BeforeAfter_Agg.csv  same, mean over repetitions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Root = [jbo_paths('data') '/Experiments with SS-OCT 1300 nm (Twin OCT)'];
ExpRoot = fullfile(Root, '2026-11-25_MB_Multimeridian_Experiments');
addpath(fullfile(ExpRoot, 'Scripts'));
SumDir = fullfile(ExpRoot, 'Results', 'Summary');
B = readtable(fullfile(SumDir, 'Before_Shadow_Cleaning', 'Summary_25_11.csv'));
A = readtable(fullfile(SumDir, 'Summary_25_11.csv'));
[ok, ia] = ismember(B.Experiment, A.Experiment);
B = B(ok, :); A = A(ia(ok), :);

est = {'PG1D', 'PG1D_TV', 'PG2D', 'PG2D_TV'};
T = table(B.Experiment, B.Period_us, B.Meridians, B.Rep, 'VariableNames', {'Experiment', 'Period_us', 'Meridians', 'Rep'});
T.Grade = cellfun(@Grade_25_11_2026, T.Experiment, 'UniformOutput', false);
nSh = nan(height(T), 1); nPxB = nan(height(T), 4); nPxA = nPxB;
for i = 1:height(T)
    d = fullfile(ExpRoot, 'Results', T.Grade{i}, T.Experiment{i});
    S = load(fullfile(d, 'Results_MMB.mat'), 'Info', 'Stats');
    O = load(fullfile(d, 'Originals', 'Results_MMB.mat'), 'Stats');
    nSh(i) = S.Info.Clean.nShadowExtra;
    nPxA(i, :) = S.Stats.ValidPx'; nPxB(i, :) = O.Stats.ValidPx';
end
T.ShadowTraces = nSh;
for e = 1:4
    for sfx = {'', '_DF'}
        c = ['c_' est{e} sfx{1}];
        T.([c '_before']) = B.(c); T.([c '_after']) = A.(c); T.([c '_change']) = round(A.(c) - B.(c), 2);
    end
    for sfx = {'', '_DF'}
        c = ['Ep_' est{e} sfx{1}];
        T.([c '_before']) = B.(c); T.([c '_after']) = A.(c);
    end
    T.(['Px_' est{e} '_before']) = nPxB(:, e); T.(['Px_' est{e} '_after']) = nPxA(:, e);
end
writetable(T, fullfile(SumDir, 'ShadowCleaning_BeforeAfter.csv'));

[G, gP, gM] = findgroups(T.Period_us, T.Meridians);
Agg = table(gP, gM, splitapply(@numel, T.Rep, G), round(splitapply(@mean, T.ShadowTraces, G)), ...
    'VariableNames', {'Period_us', 'Meridians', 'nRep', 'ShadowTraces'});
v = T.Properties.VariableNames;
for k = find(startsWith(v, {'c_', 'Ep_', 'Px_'}))
    Agg.(v{k}) = round(splitapply(@(x) mean(x, 'omitnan'), T.(v{k}), G), 2);
end
writetable(Agg, fullfile(SumDir, 'ShadowCleaning_BeforeAfter_Agg.csv'));
disp(Agg(:, {'Period_us', 'Meridians', 'nRep', 'ShadowTraces', 'c_PG1D_before', 'c_PG1D_after', ...
    'c_PG2D_TV_before', 'c_PG2D_TV_after', 'c_PG2D_TV_DF_before', 'c_PG2D_TV_DF_after', 'Px_PG2D_TV_before', 'Px_PG2D_TV_after'}));
