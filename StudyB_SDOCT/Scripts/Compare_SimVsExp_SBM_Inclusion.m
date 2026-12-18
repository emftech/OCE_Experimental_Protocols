%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Compare_SimVsExp_SBM_Inclusion : simulated SBM soft inclusion (INC1006,
% close-out set) against the IE06en10 experiments, same estimator (2D PG-TV,
% 11 px kernel on ~100 x 100, no DF), same ROI rules, x right / y down.
% The experiment is rotated 180 deg (thesis view). Simulation statistics are
% given twice: all valid pixels, and only where the experiment is also valid
% (experimental mask moved so that the two inclusions coincide).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SD = [jbo_paths('data') '/SD-OCT-1310nm']; set(0,'DefaultFigureVisible','off','DefaultAxesFontSize',14);
Sim = [jbo_paths('sim_results') '/SDOCT_Closeout_30-11-2026/INC1006/SBM'];
Out = fullfile(SD,'Results','Inclusions_30-11-2026_SBM','Summary'); load(fullfile(Out,'Keep.mat'),'Keep','Ell'); load(fullfile(Out,'SimMaps_1p3mm.mat'),'SimMaps');   % from Recompute_SimSBM_Kernel
eS = [2 2 2.25 1.5]; e = Ell.IE06en10; eE = [-e(1) -e(2) e(3) e(4)]; Tb = {}; G = struct();
for T = [1000 660]
    key = sprintf('T%d',T); d = dir(fullfile(Sim,'**',sprintf('SBM_SimResults_*_%dus.mat',T))); tag = '1000Hz'; if T==660, tag='1515Hz'; end
    nm = fieldnames(Keep); nm = nm(startsWith(nm,['IE06en10_SBM_' tag])); X = struct([]);
    for i = 1:numel(nm)
        K = Keep.(nm{i}); X(i).x = -fliplr(K.M.x(:)'); X(i).y = -fliplr(K.M.y(:)'); X(i).E = rot90(K.M.TV,2); X(i).src = -K.src;
        a = st(X(i).E,X(i).x,X(i).y,eE,X(i).src,[]); Tb(end+1,:) = [{'Experiment',1e6/T,nm{i},31},a]; %#ok<SAGROW>
    end
    for i = 1:numel(d)
        L = load(fullfile(d(i).folder,d(i).name),'Results'); R = L.Results; n = R.Metadata.nBscans;
        W = SimMaps(strcmp(string({SimMaps.Medium}),'INC1006') & [SimMaps.T]==T & [SimMaps.n]==n); M = struct('Elastogram_Masked',W.E,'Xaxis_mm',W.x,'Yaxis_mm',W.y);   % 1.3 mm kernel, as the experiment
        x = M.Xaxis_mm(:)'; y = M.Yaxis_mm(:)';
        a = st(M.Elastogram_Masked,x,y,eS,[0 0],[]); Tb(end+1,:) = [{'Simulation',1e6/T,'all valid pixels',n},a]; %#ok<SAGROW>
        [xx,yy] = meshgrid(x,y); V = false([size(xx) numel(X)]);
        for j = 1:numel(X), V(:,:,j) = interp2(X(j).x,X(j).y,double(isfinite(X(j).E)),xx-eS(1)+eE(1),yy-eS(2)+eE(2),'nearest',0) > 0; end
        a = st(M.Elastogram_Masked,x,y,eS,[0 0],V(:,:,best(X))); Tb(end+1,:) = [{'Simulation',1e6/T,'where experiment valid',n},a]; %#ok<SAGROW>
        if n == 41, G.(key).sim = struct('x',x,'y',y,'E',M.Elastogram_Masked); gt = R.GroundTruth; G.(key).gt = [mode(round(gt.GT_SpeedMap(gt.Bkg_Mask),6)) mode(round(gt.GT_SpeedMap(gt.Inc_Mask),6))]; end
    end
    G.(key).exp = X(best(X)); G.(key).nm = nm{best(X)};
    Tb(end+1,:) = {'True',1e6/T,'simulated medium',NaN,G.(key).gt(1),0,G.(key).gt(2),0,G.(key).gt(2)/G.(key).gt(1),NaN,NaN,NaN}; %#ok<SAGROW>
end
Tb = cell2table(Tb,'VariableNames',{'Source','f_Hz','Case','N_B','bg','bg_Ep','inc','inc_Ep','ratio','CNR','bg_mm2','inc_mm2'}); disp(Tb);
writetable(Tb,fullfile(Out,'SimVsExp_SBM_Inclusion.csv')); copyfile(fullfile(Out,'SimVsExp_SBM_Inclusion.csv'),fullfile(SD,'Manuscript_JBO_Inputs'));
f = figure('Color','w','Position',[0 0 1900 980]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact'); p = 0; ks = {'T1000','T660'}; hz = {'1000 Hz','1515 Hz'}; fv = 1e6./[1000 660];
for r = 1:2
    g = G.(ks{r}); [x,y] = deal(linspace(-6,6,300)); [X0,Y0] = meshgrid(x,y); GT = g.gt(1)*ones(300); GT(((X0-2)/2.25).^2+((Y0-2)/1.5).^2<=1) = g.gt(2);
    ax = nexttile(tl); p = p+1; mp(ax,x,y,GT,eS,[0 0]); ttl(ax,p,['Simulated medium, ' hz{r}]);
    ax = nexttile(tl); p = p+1; mp(ax,g.sim.x,g.sim.y,g.sim.E,eS,[0 0]); ttl(ax,p,['Simulated SBM, 41 B-lines, ' hz{r}]);
    ax = nexttile(tl); p = p+1; mp(ax,g.exp.x,g.exp.y,g.exp.E,eE,g.exp.src); ttl(ax,p,['Measured SBM, 31 B-lines, ' hz{r}]); cb = colorbar(ax); ylabel(cb,'Phase speed [m/s]');
    ax = nexttile(tl); p = p+1; hold(ax,'on'); co = [0 .45 .74;.85 .33 .1]; q = abs(Tb.f_Hz-fv(r))<1; c = {'bg','inc'}; hh = gobjects(1,2);
    for k = 1:2
        s = Tb(q & Tb.Source=="Simulation" & Tb.Case=="all valid pixels" & Tb.N_B==41,:); w = Tb(q & Tb.Source=="Simulation" & Tb.Case=="where experiment valid" & Tb.N_B==41,:); z = Tb.(c{k})(q & Tb.Source=="Experiment");
        hh(k) = plot(ax,1:4,[g.gt(k) s.(c{k}) w.(c{k}) mean(z)],'o-','Color',co(k,:),'MarkerFaceColor',co(k,:),'MarkerSize',9,'LineWidth',2); plot(ax,4+linspace(.12,.3,numel(z)),z,'.','Color',co(k,:),'MarkerSize',16);
    end
    hold(ax,'off'); xlim(ax,[.6 4.5]); ylim(ax,[2 9]); grid(ax,'on'); box(ax,'on'); set(ax,'XTick',1:4,'XTickLabel',{'True','Sim','Sim, exp. mask','Measured'}); xtickangle(ax,25); ylabel(ax,'Median phase speed [m/s]'); legend(ax,hh,{'background','inclusion'},'Location','north','Orientation','horizontal'); ttl(ax,p,['ROI medians, ' hz{r}]);
end
exportgraphics(f,fullfile(SD,'Manuscript_JBO_Inputs','Fig_SBM_Inclusion_Sim_vs_Exp.png'),'Resolution',200); copyfile(fullfile(SD,'Manuscript_JBO_Inputs','Fig_SBM_Inclusion_Sim_vs_Exp.png'),Out);

function b = best(X), [~,b] = max(arrayfun(@(q) nnz(isfinite(q.E)),X)); end
function a = st(E,x,y,e,src,V)
[X,Y] = meshgrid(x,y); r = ((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; v = isfinite(E); if ~isempty(V), v = v & V; end
rs = hypot(X-src(1),Y-src(2)); in = v & r<=1 & rs>=1.5; bg = v & r>=1.3^2 & rs<=5 & rs>=1.5; B = E(bg); I = E(in); dA = mean(diff(x))*mean(diff(y));
a = {median(B),100*std(B)/mean(B),median(I),100*std(I)/mean(I),median(I)/median(B),abs(mean(B)-mean(I))/sqrt((var(B)+var(I))/2),nnz(bg)*dA,nnz(in)*dA};
end
function mp(ax,x,y,E,e,src)
im = imagesc(ax,x,y,E); set(im,'AlphaData',isfinite(E)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15],'XLim',[-6 6],'YLim',[-6 6]); colormap(ax,turbo); clim(ax,[2 10]); hold(ax,'on'); t = linspace(0,2*pi,200);
plot(ax,e(1)+e(3)*cos(t),e(2)+e(4)*sin(t),'w--','LineWidth',2); plot(ax,src(1),src(2),'w+','MarkerSize',12,'LineWidth',2.5); hold(ax,'off'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
end
function ttl(ax,p,t), title(ax,sprintf('(%s) %s',char('a'+p-1),t),'FontSize',14,'FontWeight','bold'); end
