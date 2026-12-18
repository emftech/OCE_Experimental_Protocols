%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Analyze_Inclusions_SBM_30_11_2026
%
% Background / inclusion statistics, fixed-scale figures, row-banding test
% and summary CSV of the 16 SBM inclusion runs of 30-11-2026.
% Display: x right, y DOWN. The inclusion ROIs come from the surface maps
% (not from the speed maps). In the galvo frame both inclusions lie at
% (-x, -y) of the needle; the thesis medium has (+x, +y), so the composite
% figures are also given rotated 180 deg (x' = -x, y' = -y, no mirror).
% CNR = |m_bg - m_inc| / sqrt((s_bg^2 + s_inc^2)/2) (Compute_CNR_Masks).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L, 'SD-OCT-1310nm');
T = fullfile(L, 'Experiments with SS-OCT 1300 nm (Twin OCT)');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing')));
addpath(fullfile(SD,'Codes','SBM_Inclusion_Analysis'));
Root = fullfile(SD,'Results','Inclusions_30-11-2026_SBM'); set(0,'DefaultFigureVisible','off');
Out = fullfile(Root,'Summary'); if ~isfolder(Out), mkdir(Out); end
Ell.IE06en10 = [-3.1 -2.0 2.25 1.50];     % centre + semi-axes [mm], galvo frame
Ell.IN06en10 = [-3.7 -2.2 2.50 2.50];     % dome, approximate
CL = [2 10]; d = dir(fullfile(Root,'*','Results_SBM.mat'));
Rows = {}; Full = {}; Keep = struct();
for i = 1:numel(d)
    [~, nm] = fileparts(d(i).folder); ph = nm(1:8); e = Ell.(ph);
    Q = load(fullfile(d(i).folder,d(i).name),'SurfMotion','needle','x_mm','y_mm','Info','Res','ResDF','Stats','StatsDF');
    I = Q.Info; src = I.Source_mm; tk = regexp(nm,'_(\d+)Hz_.*_(\d+)mV_r(\d)','tokens','once');
    M = cell(2,2);                                        % {grid, DF}
    M{1,1} = struct('x',Q.Res.x_mm,'y',Q.Res.y_mm,'PG',Q.Res.Maps.PG2D,'TV',Q.Res.Maps.PG2D_TV);
    M{1,2} = struct('x',Q.Res.x_mm,'y',Q.Res.y_mm,'PG',Q.ResDF.Maps.PG2D,'TV',Q.ResDF.Maps.PG2D_TV);
    M{2,1} = SBM_Inc_Recompute(Q); M{2,2} = SBM_Inc_Recompute(Q,'DF',true);
    rp = M{2,1}.RevPhase_Alines; U = M{2,1}.U;
    G = {'native','matched'}; D = {'noDF','DF'}; s = struct();
    for g = 1:2, for k = 1:2, for est = ["PG" "TV"]
        q = M{g,k}; a = roi(q.(est), q.x, q.y, e, src);
        % DF makes noise pass R2: an inclusion value with DF counts only if the matched grid supports it without DF
        u = roi(M{2,1}.(est), M{2,1}.x, M{2,1}.y, e, src);
        if isnan(u.inc), a.inc = NaN; a.contrast = NaN; a.CNR = NaN; end
        Full(end+1,:) = {nm,G{g},D{k},char("2D "+replace(est,"TV","PG-TV")),a.med,a.Ep,a.n,a.bg,a.EpBg,a.nbg,a.inc,a.ninc,a.contrast,a.CNR}; %#ok<SAGROW>
        s.(G{g}+"_"+D{k}+"_"+est) = a;
    end, end, end
    a = s.matched_noDF_TV; b = s.matched_DF_TV; ratio = I.Detection.CohExc/I.Detection.Threshold;
    if ~I.Detection.Detected, v = 'no'; elseif ratio < 1.5, v = 'marginal'; else, v = 'yes'; end
    n = s.native_noDF_TV; nd = s.native_DF_TV; np = s.native_noDF_PG; ndp = s.native_DF_PG;
    mp = s.matched_noDF_PG; mdp = s.matched_DF_PG;
    Rows(end+1,:) = {nm,str2double(tk{1}),str2double(tk{2}),str2double(tk{3}),I.Spectrum.SNR_dB,I.Detection.CohExc,I.Detection.Threshold,v, ...
        np.med,np.Ep,n.med,n.Ep,n.n,ndp.med,ndp.Ep,nd.med,nd.Ep,nd.n, mp.med,mp.Ep,a.med,a.Ep,a.n,mdp.med,mdp.Ep,b.med,b.Ep,b.n, ...
        a.bg,a.EpBg,a.nbg,a.inc,a.ninc,a.contrast,a.CNR, b.bg,b.EpBg,b.nbg,b.inc,b.ninc,b.contrast,b.CNR, rp,src(1),src(2)}; %#ok<SAGROW>
    % per-run figure, fixed 2-10 m/s
    f = figure('Color','w','Position',[0 0 1700 900]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
    for g = 1:2, for est = ["PG" "TV"], for k = 1:2
        ax = nexttile(tl,(g-1)*4+(est=="TV")*2+k); q = M{g,k}; smap(ax,q.x,q.y,q.(est),CL,e,src,0);
        title(ax,sprintf('%s, %s',replace("2D "+est,"TV","PG-TV"),D{k})); if k==1&&est=="PG", ylabel(ax,{[G{g} ' grid'],'y [mm]'}); end
    end, end, end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb,'Phase speed [m/s]');
    title(tl,{strrep(nm,'_',' '),'x right, y down (galvo frame); dashed = inclusion from the surface map; + = needle'},'FontWeight','bold');
    exportgraphics(f,fullfile(d(i).folder,'Elastograms_noDF_vs_DF_2to10mps.png'),'Resolution',160); close(f);
    f = figure('Color','w','Position',[0 0 620 560]); ax = axes(f); pmap(ax,Q.x_mm,Q.y_mm,U,e,src,0); cb = colorbar(ax); ylabel(cb,'Phase [rad]');
    title(ax,{strrep(nm,'_',' '),'recovered phase (x right, y down)'},'FontSize',11); exportgraphics(f,fullfile(d(i).folder,'Recovered_Phase.png'),'Resolution',160); close(f);
    Keep.(nm) = struct('x',Q.x_mm,'y',Q.y_mm,'U',U,'M',M{2,1},'MDF',M{2,2},'Nat',M{1,1},'src',src,'f',I.Spectrum.f_equiv_Hz,'Sp',I.Spectrum.Amp,'SNR',I.Spectrum.SNR_dB,'fexc',I.f_exc);
    fprintf('%s done\n',nm);
end
h = {'Run','f_Hz','Drive_mV','Rep','SNR_dB','Coh','CohNullP95','Detected', ...
 'nat_PG_med','nat_PG_Ep','nat_TV_med','nat_TV_Ep','nat_px','nat_PG_DF_med','nat_PG_DF_Ep','nat_TV_DF_med','nat_TV_DF_Ep','nat_DF_px', ...
 'mat_PG_med','mat_PG_Ep','mat_TV_med','mat_TV_Ep','mat_px','mat_PG_DF_med','mat_PG_DF_Ep','mat_TV_DF_med','mat_TV_DF_Ep','mat_DF_px', ...
 'bg','bg_Ep','bg_px','inc','inc_px','contrast','CNR','bg_DF','bg_DF_Ep','bg_DF_px','inc_DF','inc_DF_px','contrast_DF','CNR_DF','RevOffset_Alines','src_x','src_y'};
S = cell2table(Rows,'VariableNames',h); Sr = S; for c = 1:width(Sr), if isnumeric(Sr.(c)), Sr.(c) = round(Sr.(c),2); end, end
writetable(Sr,fullfile(Root,'Summary_Inclusions_SBM_30-11-2026.csv'));
F = cell2table(Full,'VariableNames',{'Run','Grid','Filter','Estimator','Median','Ep','Px','Bg','Bg_Ep','Bg_px','Inc','Inc_px','Contrast','CNR'});
writetable(F,fullfile(Out,'All_Estimators_Inclusions_SBM_30-11-2026.csv')); save(fullfile(Out,'Keep.mat'),'Keep','Ell','S','F','-v7.3');

%% Row-banding test: best inclusion run and the 30-11 homogeneous 1 Vpp run
Tst = {fullfile(Root,'IE06en10_SBM_1000Hz_NB31_NF100_65mV_r1','Results_SBM.mat'), ...
  fullfile(SD,'Results','Testing_30-11-2026','SBM_1515Hz','OCE_SBM_Raster_346A_21B_44M_50SS_1000mVpp_1515p15Hz','Results_SBM.mat')};
B = {}; Bmaps = cell(2,2);
for t = 1:2
    Q = load(Tst{t},'SurfMotion','needle','x_mm','y_mm','Info'); [~,nm] = fileparts(fileparts(Tst{t})); src = Q.Info.Source_mm;
    for off = [-3 -2 -1 0 1 2 3], for g = ["native" "matched"]
        O = SBM_Inc_Recompute(Q,'RevOffset',off,'Grid',g); v = O.TV(isfinite(O.TV));
        B(end+1,:) = {nm,char(g),off,median(v),100*std(v)/mean(v),numel(v),band(O.TV),O.RowCoh,O.RevPhase_Alines}; %#ok<SAGROW>
        if off==0, Bmaps{t,1+(g=="matched")} = O; end
    end, end
    c = arrayfun(@(l) SBM_Inc_Recompute(Q,'Lag',l,'PG',false).RowCoh,-12:12); [~,j] = max(c);
    fprintf('%s: best common galvo-lag correction %d A-lines (row coherence %.3f vs %.3f at 0)\n',nm,j-13,c(j),c(13));
end
B = cell2table(B,'VariableNames',{'Run','Grid','RevOffset_Alines','TV_median','TV_Ep','Px','RowBanding_pct','RowCoherence','ResidualOffset_Alines'});
disp(B); writetable(B,fullfile(Out,'RowBanding_Test.csv')); save(fullfile(Out,'Banding.mat'),'B','Bmaps');

function a = roi(E,x,y,e,src)
[X,Y] = meshgrid(x,y); r = ((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; v = isfinite(E); rs = hypot(X-src(1),Y-src(2));
in = v & r<=1; bg = v & r>=1.3^2 & rs<=5; w = E(v); dA = (x(2)-x(1))*(y(2)-y(1));
a = struct('med',median(w),'Ep',100*std(w)/mean(w),'n',nnz(v),'bg',median(E(bg)),'EpBg',100*std(E(bg))/mean(E(bg)),'nbg',nnz(bg),'inc',NaN,'ninc',nnz(in),'contrast',NaN,'CNR',NaN);
if nnz(in)*dA >= 1.0                                   % at least 1 mm^2 of valid inclusion
    a.inc = median(E(in)); a.contrast = a.inc/a.bg; a.CNR = abs(mean(E(bg))-mean(E(in)))/sqrt((var(E(bg))+var(E(in)))/2);
end
end
function b = band(E)                                   % row-to-row alternation of the row-median speed [% of median]
m = median(E,2,'omitnan'); m(sum(isfinite(E),2)<0.05*size(E,2)) = NaN; m0 = movmedian(m,round(size(E,1)/8),'omitnan'); b = 100*std(m-m0,'omitnan')/median(E(:),'omitnan');
end
function smap(ax,x,y,E,CL,e,src,rot)
s = 1-2*rot; im = imagesc(ax,s*x,s*y,E); set(im,'AlphaData',isfinite(E)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15],'XLim',[-6.1 6.1],'YLim',[-6.3 6.3]); colormap(ax,turbo); clim(ax,CL); ov(ax,e,src,s,'w');
end
function pmap(ax,x,y,U,e,src,rot)
s = 1-2*rot; im = imagesc(ax,s*x,s*y,angle(U)); set(im,'AlphaData',isfinite(U)); axis(ax,'image','ij'); set(ax,'Color',[.6 .6 .6]); colormap(ax,SBM_PhaseCmap); clim(ax,[-pi pi]); ov(ax,e,src,s,'k');
end
function ov(ax,e,src,s,c)
t = linspace(0,2*pi,200); hold(ax,'on'); plot(ax,s*(e(1)+e(3)*cos(t)),s*(e(2)+e(4)*sin(t)),'--','Color',c,'LineWidth',1.6); plot(ax,s*src(1),s*src(2),'+','Color',c,'MarkerSize',10,'LineWidth',2); hold(ax,'off'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
end
