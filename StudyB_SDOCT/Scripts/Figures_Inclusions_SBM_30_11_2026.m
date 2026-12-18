%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Figures_Inclusions_SBM_30_11_2026 : composite (a, b, c ...) figures of the
% 30-11-2026 SBM inclusion runs, after Analyze_Inclusions_SBM_30_11_2026.
% Axes: x right, y DOWN. ThesisView = the measured frame rotated 180 deg
% (x' = -x, y' = -y; a rotation, not a mirror) so that the inclusion lies
% below-right of the source, as in the thesis medium. Data are not changed.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L,'SD-OCT-1310nm'); T = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing'))); addpath(fullfile(SD,'Codes','SBM_Inclusion_Analysis'));
Root = fullfile(SD,'Results','Inclusions_30-11-2026_SBM'); Out = fullfile(Root,'Summary'); set(0,'DefaultFigureVisible','off');
load(fullfile(Out,'Keep.mat')); load(fullfile(Out,'Banding.mat')); MS = fullfile(SD,'Manuscript_JBO_Inputs'); if ~isfolder(MS), mkdir(MS); end
set(0,'DefaultAxesFontSize',14,'DefaultAxesFontName','Helvetica');
for ph = ["IE06en10" "IN06en10"]                         % median surface depth [mm, air]
    d = dir(fullfile(Root,ph+"*",'Results_SBM.mat')); A = []; xc = linspace(-6,6,346);
    for i = 1:numel(d), Q = load(fullfile(d(i).folder,d(i).name),'SurfDepth','x_mm','y_mm','Info'); A(:,:,i) = interp1(Q.x_mm(:)/max(Q.x_mm)*6,Q.SurfDepth',xc)'; end %#ok<SAGROW>
    Z.(ph) = struct('x',xc,'y',Q.y_mm,'S',medfilt2(median(A,3),[3 15],'symmetric')*Q.Info.Cfg.OCT.axial_pixel_res/1e3);
end
Sets.IE06en10 = {'IE06en10_SBM_1000Hz_NB31_NF100_65mV_r1','IE06en10_SBM_1515Hz_NB31_NF66_140mV_r1'};
Sets.IN06en10 = {'IN06en10_SBM_1000Hz_NB21_40mV_r1','IN06en10_SBM_1515Hz_NB21_80mV_r1'};
for rot = [0 1]
    vn = ["GalvoFrame" "ThesisView"]; vt = ["galvo frame" "rotated 180° (thesis view)"]; s = 1-2*rot;
    dst = Out; if rot, dst = MS; end
    for ph = ["IE06en10" "IN06en10"]
        e = Ell.(ph); f = figure('Color','w','Position',[0 0 1900 960]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact'); p = 0;
        for j = 1:2
            K = Keep.(Sets.(ph){j}); hz = sprintf('%.0f Hz',K.fexc);
            ax = nexttile(tl); p = p+1;
            if j == 1
                imagesc(ax,s*Z.(ph).x,s*Z.(ph).y,Z.(ph).S); axis(ax,'image','ij'); colormap(ax,parula); cb = colorbar(ax); ylabel(cb,'Depth [mm, air]'); ov(ax,e,K.src,s,'k'); clim(ax,prctile(Z.(ph).S(:),[2 98])); ttl(ax,p,{'OCT surface depth',char('x right, y down, '+vt(rot+1))});
            else
                stem(ax,K.f/1e3,20*log10(K.Sp/median(K.Sp(2:end))),'Color',[.45 .45 .45],'Marker','none','LineWidth',2); hold(ax,'on'); k = find(abs(K.f-K.fexc)<1,1); stem(ax,K.f(k)/1e3,20*log10(K.Sp(k)/median(K.Sp(2:end))),'r','filled','LineWidth',2.5); hold(ax,'off');
                xlim(ax,[0.1 10]); grid(ax,'on'); axis(ax,'square'); xlabel(ax,'Equivalent frequency [kHz]'); ylabel(ax,'Level over median [dB]'); ttl(ax,p,['Frame spectrum, ' hz]);
            end
            ax = nexttile(tl); p = p+1; im = imagesc(ax,s*K.x,s*K.y,angle(K.U)); set(im,'AlphaData',isfinite(K.U)); axis(ax,'image','ij'); set(ax,'Color',[.6 .6 .6]); colormap(ax,SBM_PhaseCmap); clim(ax,[-pi pi]); ov(ax,e,K.src,s,'k'); ttl(ax,p,['Recovered phase, ' hz]);
            for M = {K.M,'2D PG-TV, ';K.MDF,'2D PG-TV + DF, '}'
                ax = nexttile(tl); p = p+1; smap(ax,M{1},s,e,K.src); ttl(ax,p,[M{2} hz]);
            end
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb,'Phase speed [m/s]','FontSize',15);
        % no figure title (it collides with the panel titles): the orientation is stated in panel (a)
        exportgraphics(f,fullfile(dst,"Fig_SBM_"+ph+"_Composite_"+vn(rot+1)+".png"),'Resolution',200); close(f);
    end
    % repeatability, all eight IE runs
    nm = fieldnames(Keep); nm = nm(startsWith(nm,'IE')); e = Ell.IE06en10; f = figure('Color','w','Position',[0 0 1900 980]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
    for i = 1:8
        K = Keep.(nm{i}); r = S(strcmp(S.Run,nm{i}),:); ax = nexttile(tl); smap(ax,K.M,s,e,K.src);
        ttl(ax,i,{sprintf('%d Hz, %d mV, r%d',r.f_Hz,r.Drive_mV,r.Rep),sprintf('bg %.2f, inc %.2f m/s, CNR %.1f',r.bg,r.inc,r.CNR)});
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb,'Phase speed [m/s]','FontSize',15);
    title(tl,"SBM repeatability, IE06en10, 2D PG-TV without DF: x right, y down, "+vt(rot+1),'FontSize',17,'FontWeight','bold');
    exportgraphics(f,fullfile(dst,"Fig_SBM_IE06en10_Repeatability_"+vn(rot+1)+".png"),'Resolution',200); close(f);
end
% kernel size and timing test (homogeneous phantom + inclusion)
f = figure('Color','w','Position',[0 0 1900 1000]); tl = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact'); un = unique(B.Run,'stable'); nmT = {'IE06en10, 1000 Hz','homogeneous phantom, 1515 Hz'}; p = 0;
for t = [2 1]
    for g = 1:2
        ax = nexttile(tl); p = p+1; O = Bmaps{t,g}; im = imagesc(ax,O.x,O.y,O.TV); set(im,'AlphaData',isfinite(O.TV)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15]); colormap(ax,turbo); clim(ax,[2 10]); cb = colorbar(ax); ylabel(cb,'Phase speed [m/s]'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
        gn = ["native" "matched"]; w = B(strcmp(B.Run,un{t})&strcmp(B.Grid,gn(g))&B.RevOffset_Alines==0,:); kt = {'0.38 mm kernel','1.3 mm kernel'};
        ttl(ax,p,{[nmT{t} ', ' kt{g}],sprintf('E_p %.1f %%, row banding %.1f %%',w.TV_Ep,w.RowBanding_pct)});
    end
    ax = nexttile(tl); p = p+1; hold(ax,'on'); mk = {'o-','s-'}; co = [0 .45 .74; .85 .33 .1];
    for g = 1:2, w = B(strcmp(B.Run,un{t})&strcmp(B.Grid,gn(g)),:); plot(ax,w.RevOffset_Alines,w.RowBanding_pct,mk{g},'Color',co(g,:),'LineWidth',2,'MarkerSize',8,'MarkerFaceColor',co(g,:)); end
    hold(ax,'off'); grid(ax,'on'); box(ax,'on'); ylim(ax,[0 inf]); legend(ax,kt,'Location','north'); xlabel(ax,'Timing offset of reverse B-lines [A-lines]'); ylabel(ax,'Row banding [% of median speed]'); ttl(ax,p,'Timing-offset test');
end
title(tl,'Origin of the SBM row banding: estimator kernel, not timing (2D PG-TV, no DF)','FontSize',17,'FontWeight','bold');
exportgraphics(f,fullfile(MS,'Fig_SBM_RowBanding_Kernel_vs_Timing.png'),'Resolution',200); copyfile(fullfile(MS,'Fig_SBM_RowBanding_Kernel_vs_Timing.png'),Out); close(f);
% effect of the 'peak' analysis frequency on earlier SBM runs (native grid, as processed)
d = dir(fullfile(SD,'Results','**','Results_SBM.mat')); d = d(~contains({d.folder},'Inclusions_30-11')); C = {};
for i = 1:numel(d)
    Q = load(fullfile(d(i).folder,d(i).name),'SurfMotion','needle','x_mm','y_mm','Info','Stats'); I = Q.Info; rs = (1-I.f_an/I.f_exc)*(I.SBM.Cfg.nAscans+I.SBM.Cfg.nTurnSamples)/I.SBM.P;
    if abs(rs) < 0.005, continue; end
    O = SBM_Inc_Recompute(Q,'Grid','native'); O2 = SBM_Inc_Recompute(Q); q = @(v) v(isfinite(v)); v = q(O.TV); v2 = q(O2.TV);
    [a,b] = fileparts(d(i).folder); [~,a] = fileparts(a); C(end+1,:) = {a,b,I.f_exc,I.f_an,rs,Q.Stats.Median(2),Q.Stats.Ep(2),median(v),100*std(v)/mean(v),median(v2),100*std(v2)/mean(v2)}; %#ok<SAGROW>
end
C = cell2table(C,'VariableNames',{'Group','Run','f_exc','f_an_peak','PhaseRamp_cyc_per_row','TV_peak','Ep_peak','TV_exact','Ep_exact','TV_exact_matched','Ep_exact_matched'}); disp(C); writetable(C,fullfile(Out,'PeakMode_vs_ExactBin_EarlierRuns.csv'));

function ttl(ax,p,t), t = cellstr(t); t{1} = sprintf('(%s) %s',char('a'+p-1),t{1}); title(ax,t,'FontSize',14,'FontWeight','bold'); end
function smap(ax,M,s,e,src)
im = imagesc(ax,s*M.x,s*M.y,M.TV); set(im,'AlphaData',isfinite(M.TV)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15],'XLim',[-6.1 6.1],'YLim',[-6.3 6.3]); colormap(ax,turbo); clim(ax,[2 10]); ov(ax,e,src,s,'w');
end
function ov(ax,e,src,s,c)
t = linspace(0,2*pi,200); hold(ax,'on'); plot(ax,s*(e(1)+e(3)*cos(t)),s*(e(2)+e(4)*sin(t)),'--','Color',c,'LineWidth',2); plot(ax,s*src(1),s*src(2),'+','Color',c,'MarkerSize',12,'LineWidth',2.5); hold(ax,'off'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
end
