%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Background / inclusion medians of the measured multimeridian MB runs of
% 30-11-2026 (no directional filter, 2D PG-TV) with the inclusion outlines
% used for SBM (from the surface maps), and an overview figure (y down,
% galvo frame, not rotated).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
R=[jbo_paths('data') '/SD-OCT-1310nm/Results/Inclusions_30-11-2026_MB']; Ell.IE06en10=[-3.1 -2 2.25 1.5]; Ell.IN06en10=[-3.7 -2.2 2.5 2.5];
d=dir(fullfile(R,'*','Results_MMB.mat')); C={}; f=figure('Visible','off','Color','w','Position',[0 0 1900 950]); tl=tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
for i=1:numel(d)
    [~,n]=fileparts(d(i).folder); Q=load(fullfile(d(i).folder,d(i).name),'Res','Info'); s=Q.Info.Source_mm; e=Ell.(n(1:8)); x=Q.Res.x_mm; y=Q.Res.y_mm; [X,Y]=meshgrid(x,y); rs=hypot(X-s(1),Y-s(2)); q=((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2;
    for k=["PG2D" "PG2D_TV"], E=Q.Res.Maps.(k); v=isfinite(E)&rs>=1.5; b=E(v&rs<=5&q>=1.69); c=E(v&q<=1); C(end+1,:)={n,k,s(1),s(2),median(b),100*std(b)/mean(b),median(c),median(c)/median(b),abs(mean(b)-mean(c))/sqrt((var(b)+var(c))/2),numel(b),numel(c)}; end %#ok<SAGROW>
    ax=nexttile(tl); h=imagesc(ax,x,y,E); set(h,'AlphaData',isfinite(E)); axis(ax,'image','ij'); set(ax,'Color',[.2 .2 .2],'FontSize',13); colormap(ax,turbo); clim(ax,[2 10]); hold(ax,'on'); t=linspace(0,2*pi,200); plot(ax,e(1)+e(3)*cos(t),e(2)+e(4)*sin(t),'w--','LineWidth',2); plot(ax,s(1),s(2),'w+','LineWidth',2,'MarkerSize',12); title(ax,strrep(n,'_',' '),'FontSize',12);
end
cb=colorbar(ax); cb.Layout.Tile='east'; ylabel(cb,'Phase speed [m/s]'); exportgraphics(f,fullfile(R,'Overview_MB_2DPGTV.png'),'Resolution',110);
C=cell2table(C,'VariableNames',{'Run','Est','sx','sy','c_bg','Ep_bg','c_inc','ratio','CNR','n_bg','n_inc'}); disp(C); writetable(C,fullfile(R,'Summary_MB_Inclusions.csv'));
