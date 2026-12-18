%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Make_Fig_Inclusion_ExpSim : soft inclusion of the 30-11-2026 campaign,
% measured (IE06en10) against simulated with the measured medium (SetB,
% INC1006M), 2D PG-TV with the 1.3 mm kernel, no DF.
% Rows: 1000 and 1515 Hz. Columns: measured SBM (31 B-lines, median of the
% four runs), measured raster MB 50 x 50 (median of two runs), simulated SBM,
% simulated raster MB, simulated MB 24 meridians, ground truth.
% Measured maps are shown relative to the needle and rotated by 180 deg
% (x' = -(x - x_n), y' = -(y - y_n), no mirroring), the simulations in their
% own frame (source at the origin, inclusion at +x +y); x right, y down.
% Output: ../figures/fig_inclusion_expsim.png (600 dpi) and .pdf
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); T = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)'); SD = fullfile(L,'SD-OCT-1310nm');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing'))); addpath(fullfile(SD,'Codes','SBM_Inclusion_Analysis'));
B = [jbo_paths('sim_results') '/SDOCT_Measured_30-11-2026/'];
FigDir = fullfile(L,'Manuscript_JBO','figures'); set(groot,'DefaultFigureVisible','off');
xg = linspace(-6,6,241); [Xg,Yg] = meshgrid(xg); CL = [2 8]; eS = [2.40 2.92 2.25 1.5];
S = load(fullfile(B,'SimMeasured_Maps.mat'),'Maps'); SM = S.Maps;
P = cell(2,6); gtv = zeros(2,2); fz = [1000 1515];
for r = 1:2
    Tu = [1000 660]; f = fz(r);
    % measured SBM (matched grid, as the tables)
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_SBM',sprintf('IE06en10_SBM_%dHz*',f),'Results_SBM.mat')); St = [];
    for i = 1:numel(d)
        Q = load(fullfile(d(i).folder,d(i).name),'SurfMotion','needle','x_mm','y_mm','Info','Res');
        M = SBM_Inc_Recompute(Q); n = Q.Info.Source_mm(:)';
        St = cat(3,St,rot(M.x,M.y,M.TV,n,Xg,Yg));
    end
    P{r,1} = median(St,3,'omitnan');
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_RasterMB',sprintf('IE06en10_MBras_%dHz*',f),'Results_Raster.mat')); St = [];
    for i = 1:numel(d)
        Q = load(fullfile(d(i).folder,d(i).name),'Maps','Info'); q = Q.Maps.noDF; n = Q.Info.Source_mm(:)';
        St = cat(3,St,rot(q.x,q.y,q.TV,n,Xg,Yg));
    end
    P{r,2} = median(St,3,'omitnan');
    pr = ["SBM" "raster MB" "MB"];
    for c = 1:3
        k = find([SM.Set]=="SetB" & [SM.Medium]=="INC1006M" & [SM.Protocol]==pr(c) & [SM.T]==Tu(r), 1);
        m = SM(k); x = m.x; y = m.y; if ~isvector(x), x = x(1,:); y = y(:,1)'; end
        P{r,2+c} = interp2(x,y,m.E,Xg,Yg,'linear'); gtv(r,:) = m.gt;
    end
    qe = ((Xg-eS(1))/eS(3)).^2 + ((Yg-eS(2))/eS(4)).^2; G = gtv(r,1)*ones(size(Xg)); G(qe<=1) = gtv(r,2); P{r,6} = G;
end
ttl = ["Measured SBM, 31 B" "Measured raster MB" "Simulated SBM, 31 B" "Simulated raster MB" "Simulated MB, 24 mer." "Simulated medium"];
fg = figure('Color','w','Units','inches','Position',[0 0 7.0 2.75]);
tl = tiledlayout(fg,2,6,'TileSpacing','tight','Padding','compact'); lb = 'a';
for r = 1:2, for c = 1:6
    ax = nexttile(tl); h = imagesc(ax,xg,xg,P{r,c}); set(h,'AlphaData',isfinite(P{r,c})); set(ax,'Color',[.15 .15 .15]);
    axis(ax,'image'); set(ax,'YDir','reverse','FontSize',7,'XTick',-5:5:5,'YTick',-5:5:5,'TickDir','out','LineWidth',.5); clim(ax,CL); colormap(ax,turbo); hold(ax,'on');
    t = linspace(0,2*pi,180); plot(ax,eS(1)+eS(3)*cos(t),eS(2)+eS(4)*sin(t),'w--','LineWidth',.8); plot(ax,0,0,'w+','MarkerSize',5,'LineWidth',1);
    if r == 1, title(ax,ttl(c),'FontSize',6.5,'FontWeight','normal'); end
    if c > 1, ax.YTickLabel = []; else, ylabel(ax,sprintf('%d Hz\ny (mm)',fz(r))); end
    if r == 1, ax.XTickLabel = []; else, xlabel(ax,'x (mm)'); end
    text(ax,-5.6,-5.0,['(' lb ')'],'Color','w','FontWeight','bold','FontSize',7); lb = char(lb+1);
end, end
cb = colorbar(ax); cb.Layout.Tile = 'east'; ylabel(cb,'Phase speed (m/s)'); cb.FontSize = 7;
exportgraphics(fg,fullfile(FigDir,'fig_inclusion_expsim.png'),'Resolution',600);
exportgraphics(fg,fullfile(FigDir,'fig_inclusion_expsim.pdf'),'ContentType','image','Resolution',600);
fprintf('OK fig_inclusion_expsim\n');

function V = rot(x, y, E, n, Xg, Yg)
% map in the galvo frame -> relative to the needle, rotated 180 deg, on the common grid
if ~isvector(x), x = x(1,:); y = y(:,1); end; x = x(:)'; y = y(:)';
V = interp2(fliplr(-(x - n(1))), fliplr(-(y - n(2))), rot90(E,2), Xg, Yg, 'linear');
end
