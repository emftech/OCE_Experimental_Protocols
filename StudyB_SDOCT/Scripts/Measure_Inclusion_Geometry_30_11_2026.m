%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Inclusion geometry of the 30-11-2026 phantom measured from the speed maps
% (2D PG-TV, 1.3 mm kernel, no DF): mean of the raster MB runs and the SBM
% runs at 1000 Hz of each dataset, segmented at the midpoint between the
% background and inclusion medians; ellipse from the second moments of the
% largest connected low-speed region near the surface-map outline.
% Batch reference speeds: background from raster MB, inclusion from raster
% MB and SBM (IE06en10), per frequency. Output: Inclusion_Geometry_30-11.csv
% and a figure in Manuscript_JBO_Inputs (galvo frame, y down).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L,'SD-OCT-1310nm'); MJ = fullfile(SD,'Manuscript_JBO_Inputs');
set(groot,'DefaultFigureVisible','off');
Ell.IE06en10 = [-3.1 -2.0 2.25 1.50]; Ell.IN06en10 = [-3.7 -2.2 2.5 2.5];
xg = linspace(-6,6,200); [Xg,Yg] = meshgrid(xg); Rows = {};
fg = figure('Color','w','Units','inches','Position',[0 0 9 4.3]); tl = tiledlayout(fg,1,2,'TileSpacing','compact','Padding','compact');
for ph = ["IE06en10" "IN06en10"]
    S = []; src = [];
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_RasterMB',ph+"_MBras_1000Hz*",'Results_Raster.mat'));
    for i = 1:numel(d), Q = load(fullfile(d(i).folder,d(i).name),'Maps','Info'); q = Q.Maps.noDF;
        S = cat(3,S,interp2(q.x,q.y,q.TV,Xg,Yg)); src = [src; Q.Info.Source_mm(:)']; end %#ok<AGROW>
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_SBM',ph+"_SBM_1000Hz*",'Results_SBM.mat'));
    for i = 1:numel(d), Q = load(fullfile(d(i).folder,d(i).name),'Res','Info');
        if ~isfield(Q.Info,'Detected') || Q.Info.Detected, S = cat(3,S,interp2(Q.Res.x_mm,Q.Res.y_mm,Q.Res.Maps.PG2D_TV,Xg,Yg)); src = [src; Q.Info.Source_mm(:)']; end, end %#ok<AGROW>
    E = median(S,3,'omitnan'); s0 = median(src,1); e = Ell.(ph);
    rs = hypot(Xg-s0(1),Yg-s0(2)); q = ((Xg-e(1))/e(3)).^2 + ((Yg-e(2))/e(4)).^2;
    bg = median(E(isfinite(E) & rs>1.5 & rs<5 & q>1.69)); inc = median(E(isfinite(E) & q<=1));
    T = (bg + inc)/2; B = isfinite(E) & E < T & rs > 1.5 & hypot(Xg-e(1),Yg-e(2)) < 4;
    B = imopen(B,strel('disk',2)); C = bwconncomp(B); dx = xg(2)-xg(1);
    if C.NumObjects == 0, continue, end
    [~,k] = max(cellfun(@numel,C.PixelIdxList)); M = false(size(B)); M(C.PixelIdxList{k}) = true;
    P = regionprops(M,'Centroid','MajorAxisLength','MinorAxisLength','Orientation','Area');
    cx = interp1(1:numel(xg),xg,P.Centroid(1)); cy = interp1(1:numel(xg),xg,P.Centroid(2));
    a = P.MajorAxisLength*dx/2; b = P.MinorAxisLength*dx/2; th = P.Orientation;   % th: deg from x, counter-clockwise in image (y down) pixel axes
    Rows(end+1,:) = {char(ph), s0(1), s0(2), cx, cy, a, b, th, P.Area*dx^2, cx-s0(1), cy-s0(2), bg, inc, size(S,3)}; %#ok<SAGROW>
    fprintf('%s: needle (%.2f, %.2f); segmented inclusion centre (%.2f, %.2f) mm, semi-axes %.2f x %.2f mm, orientation %.0f deg, area %.1f mm^2 | bg %.2f inc %.2f m/s (%d maps)\n', ...
        ph, s0, cx, cy, a, b, th, P.Area*dx^2, bg, inc, size(S,3));
    ax = nexttile(tl); h = imagesc(ax,xg,xg,E); set(h,'AlphaData',isfinite(E)); axis(ax,'image','ij'); colormap(ax,turbo); clim(ax,[2 8]); hold(ax,'on');
    t = linspace(0,2*pi,200); plot(ax,e(1)+e(3)*cos(t),e(2)+e(4)*sin(t),'w--','LineWidth',1.5);
    ct = cosd(-th); st = sind(-th); plot(ax,cx+a*cos(t)*ct-b*sin(t)*st, cy+a*cos(t)*st+b*sin(t)*ct,'m-','LineWidth',2);
    contour(ax,xg,xg,double(M),[0.5 0.5],'k-','LineWidth',0.8); plot(ax,s0(1),s0(2),'w+','MarkerSize',10,'LineWidth',2);
    xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]'); title(ax,sprintf('%s: median of %d maps (1000 Hz)',ph,size(S,3)),'FontWeight','normal');
    cb = colorbar(ax); ylabel(cb,'Phase speed [m/s]');
end
G = cell2table(Rows,'VariableNames',{'Phantom','needle_x','needle_y','inc_x','inc_y','semi_a_mm','semi_b_mm','orient_deg','area_mm2','dx_from_needle','dy_from_needle','bg_1000','inc_1000','n_maps'});
writetable(G,fullfile(MJ,'Inclusion_Geometry_30-11.csv')); disp(G);
exportgraphics(fg,fullfile(MJ,'Fig_Inclusion_Geometry_FromSpeedMaps.png'),'Resolution',200);
