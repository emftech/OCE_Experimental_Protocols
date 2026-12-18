%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Make_Fig_Timeline : timeline of the study (fig_timeline.pdf), same layout
% as fig_story.py, with the dates of the acquisition folders (2026).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
FigDir = [jbo_paths('data') '/Manuscript_JBO/figures']; set(groot,'DefaultFigureVisible','off');
ev = {'Stage 1',{'Thesis: acquisition','simulator; MB, raster','and SBM formulated'},'sim'
      '26 Sep',{'Stage 2: MB on the','polymer phantom;','FOV error found'},'ss'
      '6 Oct',{'Multimeridian MB,','4 to 32 meridians'},'ss'
      '18 Oct',{'Stage 3: first SBM','runs; no excitation','detected'},'ss'
      '11 Nov',{'SBM recovery verified','on synthetic data'},'sim'
      '14 Nov',{'Drive tests with the','0.65 mm needle'},'ss'
      '25 Nov',{'Study A: final','MB dataset','(54 files)'},'ss'
      '25-28 Nov',{'Stage 4: move to','SD-OCT; gelatin','references'},'sd'
      '30 Nov',{'Study B: MB-SBM','test, inclusion','campaign'},'sd'};
col = struct('ss',[31 119 180]/255,'sd',[214 39 40]/255,'sim',[44 160 44]/255); n = size(ev,1);
fg = figure('Color','w','Units','inches','Position',[0 0 7.4 2.5]); a = axes(fg,'Position',[0.01 0.12 0.98 0.76],'Clipping','off'); hold(a,'on');
band = @(x0,w,c) rectangle(a,'Position',[x0 -0.09 w 0.18],'Curvature',[0.1 0.5],'FaceColor',0.18*c+0.82,'EdgeColor','none');
band(-0.4,0.8,col.sim); band(0.6,5.8,col.ss); band(6.6,1.8,col.sd);
text(a,3.5,0,'SS-OCT, 1300 nm, 200 kHz','HorizontalAlignment','center','Color',[23 79 122]/255,'FontWeight','bold','FontSize',7.5,'FontName','Times');
text(a,7.5,0,'SD-OCT, 50 kHz','HorizontalAlignment','center','Color',[140 28 28]/255,'FontWeight','bold','FontSize',7.5,'FontName','Times');
for i = 0:n-1
    d = ev{i+1,1}; t = ev{i+1,2}; c = col.(ev{i+1,3}); s = 1 - 2*mod(i,2); y = 0.55*s;
    plot(a,[i i],[0.09*s y*0.75],'Color',c,'LineWidth',0.8); plot(a,i,y*0.75,'o','Color',c,'MarkerFaceColor',c,'MarkerSize',4);
    va = 'bottom'; if s < 0, va = 'top'; end
    text(a,i,y*0.85,d,'HorizontalAlignment','center','VerticalAlignment',va,'FontWeight','bold','Color',c,'FontSize',7.5,'FontName','Times');
    text(a,i,y*0.85+0.17*s,t,'HorizontalAlignment','center','VerticalAlignment',va,'FontSize',6.3,'FontName','Times');
end
xlim(a,[-0.6 n-0.4]); ylim(a,[-1.2 1.2]); axis(a,'off');
text(a,n-0.45,-1.3,'2026; green: simulation','FontSize',6,'Color',[.4 .4 .4],'HorizontalAlignment','right','FontName','Times');
exportgraphics(fg,fullfile(FigDir,'fig_timeline.pdf'),'ContentType','vector'); fprintf('OK timeline\n');
