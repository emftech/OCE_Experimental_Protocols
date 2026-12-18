%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Raster BM (30-11-2026): which time does each A-line of a sweep see?
%   'sweep' : t = sweep start               (all A-lines of a sweep at one time)
%   'aline' : t = sweep start + (x-1) Ts    (physical, 20 us per A-line)
% Tests on IN06en10 (1000 and 1515 Hz) and IE06en10 (1000 Hz):
%  1. beam motion inside a sweep: speckle correlation between A-lines at lag L
%     inside a sweep vs the same A-line in consecutive repetitions;
%  2. temporal content inside a sweep: spectrum of the displacement phase
%     along the A-line index (20 us clock). Physical timing puts the energy at
%     f_exc -/+ the spatial term; 'sweep' timing only at the spatial term;
%  3. apparent wavelength of the recovered field with each convention
%     (median |k| of the phase gradient -> c = 2 pi f / |k|), vs raster MB;
%  4. fitted harmonic power vs drive frequency with each convention.
% Figure: Manuscript_JBO_Inputs/RasterBM_Timing_Diagnostic.png
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L,'SD-OCT-1310nm'); addpath(fullfile(SD,'Codes','SDOCT_Pipeline'));
set(groot,'DefaultFigureVisible','off','DefaultAxesFontSize',9);
Runs = ["IN06en10_BM_1000Hz_NB21_M16_40mV_r1" "IN06en10_BM_1515Hz_NB21_M16_80mV_r1" "IE06en10_BM_1000Hz_NB31_M64_65mV_r1"];
Res = struct(); Ts = 20e-6;
for ir = 1:numel(Runs)
    ExpName = Runs(ir); binFile = fullfile(SD,'Data','Inclusions 30-11-2026',ExpName+".bin");
    [Hdr,hB] = SDOCT_ReadBinHeader(binFile); Cal = SDOCT_Calibration(Hdr,'Reverse',true,'Dispersion',false);
    sh = Hdr.planned_shape(:)'; nS = sh(end); nB = sh(1); M = sh(2); nA = sh(3); f = Hdr.bm_excitation.frequency_hz; w = 2*pi*f;
    m = memmapfile(binFile,'Offset',hB,'Format',{'uint16',[nS nA M nB],'raw'}); nZ = round(2e3*1.4/Cal.dz_air_um)+1;
    R = reshape(m.Data.raw(:,:,:,round(nB/2)),nS,[]); DC = median(double(R(:,1:5:end)),2);
    J = jsondecode(fileread(strrep(binFile,'.bin','_BM_tiempos.json'))); tsw = reshape(J.clusters(1).sweep_start_s,M,nB);
    D = nan(nB,nA,M); lags = [1 2 5 10 20 50]; CorA = zeros(nB,numel(lags)); CorM = zeros(nB,1);
    for b = 1:nB
        Cx = reshape(SDOCT_SpectraToCplx(reshape(m.Data.raw(:,:,:,b),nS,[]),Cal,DC,1:nZ),nZ,nA,M);
        A = 20*log10(mean(abs(Cx),3)); [~,z] = max(A(8:end,:),[],1); z = round(smoothdata(fillmissing(z+7,'linear'),'movmedian',5));
        Bd = zeros(90,nA,M); for a = 1:nA, Bd(:,a,:) = Cx(min(z(a)+(0:89),nZ),a,:); end
        I = abs(Bd); I = (I - mean(I,1))./std(I,0,1);                            % normalized speckle per A-line
        for l = 1:numel(lags), CorA(b,l) = mean(sum(I(:,1:end-lags(l),:).*I(:,1+lags(l):end,:),1)/89,'all'); end
        CorM(b) = mean(sum(I(:,:,1:end-1).*I(:,:,2:end),1)/89,'all');
        s0 = mean(Bd,3); D(b,:,:) = -angle(sum(Bd.*conj(s0),1));
    end
    D = D - median(D,2,'omitnan');
    % 2. spectrum along the A-line index inside each sweep (20 us clock)
    nf = 4096; fax = (0:nf/2)/(nf*Ts); P = zeros(1,nf/2+1);
    for b = 1:nB, for k = 1:M, v = squeeze(D(b,:,k)); v = v - mean(v); v = v.*hann(nA)'; F = abs(fft(v,nf)).^2; P = P + F(1:nf/2+1); end, end
    P = P/max(P);
    % 3./4. recovered field with each convention
    x = linspace(-6,6,nA); y = linspace(-6,6,nB); out = struct();
    for tm = ["sweep" "aline"]
        U = complex(nan(nB,nA));
        for b = 1:nB
            t = repmat(tsw(:,b)',nA,1); if tm == "aline", t = t + (0:nA-1)'*Ts; end
            for a = 1:nA, X = [cos(w*t(a,:))' sin(w*t(a,:))' ones(M,1)]; p = X\squeeze(D(b,a,:)); U(b,a) = p(1) - 1i*p(2); end
        end
        u = U./abs(U); dx = x(2)-x(1); dy = y(2)-y(1);
        kx = angle(u(:,2:end).*conj(u(:,1:end-1)))/dx; ky = angle(u(2:end,:).*conj(u(1:end-1,:)))/dy;
        kx = movmedian(kx(1:end-1,:),15,2); ky = movmedian(ky(:,1:end-1),15,2);   % both (nB-1) x (nA-1)
        k = hypot(kx, ky); c = 2*pi*f./median(k(:),'omitnan')/1e3;
        ramp = angle(mean(u(:,2:end).*conj(u(:,1:end-1)),'all'))*nA/2/pi;
        % fitted power vs drive frequency
        fr = f + (-20:0.25:20); Pw = zeros(size(fr));
        for b = 1:nB
            t = repmat(tsw(:,b)',nA,1); if tm == "aline", t = t + (0:nA-1)'*Ts; end
            Db = squeeze(D(b,:,:)); Db = Db - mean(Db,2,'omitnan'); Db(~isfinite(Db)) = 0;
            for q = 1:numel(fr), Pw(q) = Pw(q) + mean(abs(sum(Db.*exp(-1j*2*pi*fr(q)*t),2)).^2); end
        end
        [~,q] = max(Pw);
        out.(tm) = struct('U',U,'c_grad',c,'ramp_cycles',ramp,'fr',fr,'Pw',Pw/max(Pw),'f_peak',fr(q));
        fprintf('%s | %s: ramp %.2f cycles across x, gradient speed %.2f m/s, power peak %.2f Hz (nominal %.2f)\n', ExpName, tm, ramp, c, fr(q), f);
    end
    [~,ip] = max(P(fax > 50)); fp = fax(fax > 50); fprintf('%s: within-sweep phase spectrum peak at %.0f Hz; speckle corr lag 1/2/5/10/20/50: %s | rep-to-rep %.2f\n', ...
        ExpName, fp(ip), mat2str(round(mean(CorA,1),2)), mean(CorM));
    Res.(char(ExpName)) = struct('f',f,'lags',lags,'CorA',mean(CorA,1),'CorM',mean(CorM),'fax',fax,'P',P,'x',x,'y',y,'out',out);
end
save(fullfile(SD,'Results','Inclusions_30-11-2026_RasterBM','RasterBM_Timing_Diagnostic.mat'),'Res');

% ---- figure
fg = figure('Color','w','Units','inches','Position',[0 0 10 6.4]); tl = tiledlayout(fg,2,3,'TileSpacing','compact','Padding','compact');
nmz = fieldnames(Res); cl = lines(3); lb = {'IN06en10 1000 Hz','IN06en10 1515 Hz','IE06en10 1000 Hz'};
ax = nexttile(tl); hold(ax,'on');
for i = 1:numel(nmz), q = Res.(nmz{i}); semilogx(ax,q.lags,q.CorA,'o-','Color',cl(i,:),'MarkerFaceColor',cl(i,:),'DisplayName',lb{i}); yline(ax,q.CorM,'--','Color',cl(i,:),'HandleVisibility','off'); end
set(ax,'XScale','log'); xlabel(ax,'A-line lag inside a sweep'); ylabel(ax,'Speckle correlation'); legend(ax,'Location','southwest','Box','off'); grid(ax,'on');
title(ax,'(a) Beam moves inside a sweep (dashed: same A-line, next repetition)','FontWeight','normal','FontSize',8.5);
ax = nexttile(tl,[1 2]); hold(ax,'on');
for i = 1:numel(nmz), q = Res.(nmz{i}); plot(ax,q.fax,q.P,'-','Color',cl(i,:),'DisplayName',lb{i}); xline(ax,q.f,':','Color',cl(i,:),'HandleVisibility','off'); end
xlim(ax,[0 2500]); xlabel(ax,'Frequency along the A-line index (20 \mus clock) [Hz]'); ylabel(ax,'Normalized power'); legend(ax,'Box','off'); grid(ax,'on');
title(ax,'(b) Displacement-phase spectrum inside each sweep (dotted: f_{exc})','FontWeight','normal','FontSize',8.5);
q = Res.(nmz{1});
for j = 1:2
    tm = ["sweep" "aline"]; o = q.out.(tm(j)); ax = nexttile(tl); h = imagesc(ax,q.x,q.y,angle(o.U)); set(h,'AlphaData',isfinite(o.U)); axis(ax,'image','ij');
    colormap(ax,hsv); clim(ax,[-pi pi]); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
    title(ax,sprintf('(%s) IN06en10 1000 Hz, t = %s: %.1f m/s, ramp %.1f cyc', char('b'+j), ternary(j==1,'sweep start','sweep start + (x-1)T_s'), o.c_grad, o.ramp_cycles),'FontWeight','normal','FontSize',8.5);
end
ax = nexttile(tl); hold(ax,'on'); X = categorical(lb); X = reordercats(X,lb); V = zeros(numel(nmz),2);
for i = 1:numel(nmz), V(i,:) = [Res.(nmz{i}).out.sweep.c_grad Res.(nmz{i}).out.aline.c_grad]; end
bh = bar(ax,X,V); bh(1).DisplayName = 'sweep start'; bh(2).DisplayName = 'sweep start + (x-1)T_s'; yline(ax,5.4,'k--','raster MB 5.4 m/s','HandleVisibility','off','FontSize',7);
ylabel(ax,'Speed from the phase gradient [m/s]'); legend(ax,'Box','off','Location','northeast'); grid(ax,'on'); title(ax,'(e) Apparent speed with each convention','FontWeight','normal','FontSize',8.5);
exportgraphics(fg,fullfile(SD,'Manuscript_JBO_Inputs','RasterBM_Timing_Diagnostic.png'),'Resolution',300);
function r = ternary(c,a,b), if c, r = a; else, r = b; end, end
