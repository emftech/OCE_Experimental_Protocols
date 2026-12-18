%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 18-12-2026
%
% Make_Video_Inclusion_Waves : companion videos of the soft inclusion
% (IE06en10, 30-11-2026). Wave fields Re{U exp(-i w t)} over two periods
% (phase only, amplitude-normalized; diverging blue-white-red map) for measured SBM, measured raster MB,
% simulated SBM and simulated raster MB (measured medium, SetB INC1006M),
% with the 2D PG-TV speed map of each underneath. Measured maps relative to
% the needle and rotated 180 deg as in the manuscript; x right, y down.
% Output: ../companion/videos/1<8|9>_StudyB_Inclusion_MeasuredVsSim_<f>Hz.mp4 (+ PNG of frame 1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); T = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)'); SD = fullfile(L,'SD-OCT-1310nm');
addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing'))); addpath(fullfile(SD,'Codes','SBM_Inclusion_Analysis'));
B = [jbo_paths('sim_results') '/SDOCT_Measured_30-11-2026/SetB/INC1006M/'];
Out = fullfile(L,'Manuscript_JBO','companion','videos'); set(groot,'DefaultFigureVisible','off');
xg = linspace(-6,6,241); [Xg,Yg] = meshgrid(xg); NF = hypot(Xg,Yg) < 1.5; e = [2.40 2.92 2.25 1.5]; th = linspace(0,2*pi,180);
S = load(fullfile(B,'..','..','SimMeasured_Maps.mat'),'Maps'); SM = S.Maps;
fz = [1000 1515]; Tu = [1000 660]; vn = [18 19]; bg = [.88 .88 .88];
RB = interp1([0 .5 1],[0.13 0.40 0.67; 1 1 1; 0.70 0.09 0.17],linspace(0,1,256));
for r = 1:2
    f = fz(r); U = cell(1,4); E = cell(1,4);
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_SBM',sprintf('IE06en10_SBM_%dHz*',f),'Results_SBM.mat')); d = d(1);
    Q = load(fullfile(d.folder,d.name),'SurfMotion','needle','x_mm','y_mm','Info','Res'); M = SBM_Inc_Recompute(Q); n = Q.Info.Source_mm(:)';
    U{1} = rotc(Q.Res.x_mm,Q.Res.y_mm,Q.Res.Phasor,n,Xg,Yg); E{1} = rotr(M.x,M.y,M.TV,n,Xg,Yg);
    d = dir(fullfile(SD,'Results','Inclusions_30-11-2026_RasterMB',sprintf('IE06en10_MBras_%dHz*',f),'Results_Raster.mat')); d = d(1);
    Q = load(fullfile(d.folder,d.name),'U','x','y','Maps','Info'); n = Q.Info.Source_mm(:)';
    U{2} = rotc(Q.x,Q.y,Q.U,n,Xg,Yg); q = Q.Maps.noDF; E{2} = rotr(q.x,q.y,q.TV,n,Xg,Yg);
    ds = dir(fullfile(B,'SBM','**',sprintf('SBM_SimResults_*_%dus.mat',Tu(r)))); R = load(fullfile(ds(1).folder,ds(1).name)); R = R.(char(fieldnames(R)));
    U{3} = simU(R,Xg,Yg);
    R = load(fullfile(B,'Raster_BM','50x50_Positions',sprintf('Quasi_Harmonic_Ideal_%dus',Tu(r)),sprintf('Raster_BM_50x50_SimResults_Non_Cylindrical_%dus.mat',Tu(r)))); R = R.(char(fieldnames(R)));
    U{4} = simU(R,Xg,Yg);
    pr = ["SBM" "raster MB"];
    for c = 1:2
        k = find([SM.Set]=="SetB" & [SM.Medium]=="INC1006M" & [SM.Protocol]==pr(c) & [SM.T]==Tu(r),1); m = SM(k); x = m.x; y = m.y; if ~isvector(x), x = x(1,:); y = y(:,1)'; end
        E{2+c} = interp2(x,y,m.E,Xg,Yg,'linear');
    end
    ttl = ["Measured SBM, 31 B-lines" "Measured raster MB 50x50" "Simulated SBM" "Simulated raster MB"];
    fg = figure('Color','w','Units','pixels','Position',[0 0 1600 820]); tl = tiledlayout(fg,2,4,'TileSpacing','compact','Padding','compact');
    h = gobjects(1,4); Ph = cell(1,4);
    for c = 1:4
        ax = nexttile(tl,c); P = angle(U{c}); mk = isfinite(U{c}) & abs(U{c}) > 0 & ~NF; Ph{c} = P; Ph{c}(~mk) = NaN;
        h(c) = imagesc(ax,xg,xg,cos(Ph{c})); set(h(c),'AlphaData',isfinite(Ph{c})); deco(ax,e,th,bg,'k'); clim(ax,[-1 1]); colormap(ax,RB); title(ax,sprintf('%s, %d Hz',ttl(c),f),'FontWeight','normal');
        if c == 4, cb = colorbar(ax); ylabel(cb,'cos(phase) of v_z (norm.)'); end
        ax = nexttile(tl,4+c); P = E{c}; P(NF) = NaN; g = imagesc(ax,xg,xg,P); set(g,'AlphaData',isfinite(P)); deco(ax,e,th,bg,'k'); clim(ax,[2 8]); colormap(ax,turbo); xlabel(ax,'x (mm)');
        if c == 4, cb = colorbar(ax); ylabel(cb,'Phase speed (m/s)'); end
    end
    drawnow; exportgraphics(fg,fullfile(Out,'..',sprintf('preview_%d_%dHz.png',vn(r),f)),'Resolution',100);
    vw = VideoWriter(fullfile(Out,sprintf('%d_StudyB_Inclusion_MeasuredVsSim_%dHz',vn(r),f)),'MPEG-4'); vw.FrameRate = 20; vw.Quality = 95; open(vw);
    for t = 0:79
        for c = 1:4, set(h(c),'CData',cos(Ph{c} - 2*pi*t/40)); end
        drawnow; writeVideo(vw,getframe(fg));
    end
    close(vw); close(fg); fprintf('OK %d Hz\n',f);
end

function deco(ax,e,th,bg,lc)
axis(ax,'image'); set(ax,'YDir','reverse','Color',bg,'XTick',-5:5:5,'YTick',-5:5:5,'FontSize',10); hold(ax,'on');
plot(ax,e(1)+e(3)*cos(th),e(2)+e(4)*sin(th),'--','Color',lc,'LineWidth',1.2); plot(ax,1.5*cos(th),1.5*sin(th),'-','Color',[.5 .5 .5],'LineWidth',.5); plot(ax,0,0,'k+','MarkerSize',8,'LineWidth',1.5);
end
function V = rotr(x,y,E,n,Xg,Yg)
if ~isvector(x), x = x(1,:); y = y(:,1); end; x = x(:)'; y = y(:)';
V = interp2(fliplr(-(x - n(1))), fliplr(-(y - n(2))), rot90(E,2), Xg, Yg, 'linear');
end
function V = rotc(x,y,U,n,Xg,Yg)
V = rotr(x,y,real(U),n,Xg,Yg) + 1i*rotr(x,y,imag(U),n,Xg,Yg);
end
function V = simU(R,Xg,Yg)
f = fieldnames(R); M = [];
for i = 1:numel(f), s = R.(f{i}); if isstruct(s) && isfield(s,'Complex_Field_Vz'), M = s; break; end, end
x = M.Xaxis_mm; y = M.Yaxis_mm; if ~isvector(x), x = x(1,:); y = y(:,1)'; end; U = M.Complex_Field_Vz;
[ny,nx] = size(U); ox = (nx-numel(x))/2; oy = (ny-numel(y))/2; x = x(1)+((0:nx-1)-ox)*mean(diff(x)); y = y(1)+((0:ny-1)-oy)*mean(diff(y));
V = interp2(x,y,real(U),Xg,Yg,'linear') + 1i*interp2(x,y,imag(U),Xg,Yg,'linear');
end
