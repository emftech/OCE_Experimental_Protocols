%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Measure_System_Performance_JBO
%
% Phase stability and axial resolution of the two OCT systems, from data.
%   SD-OCT 1310 nm (50 kHz): MB07_S0_null_280us_2mer (26-11-2026, no drive).
%   SS-OCT 1300 nm (200 kHz, Twin): PC_QH_285us_..._16_..._r1 (25-11-2026, Q1).
% Phase noise at the surface pixel of every lateral position, from the
% second difference over consecutive A-lines (removes drift and the slow
% wave, so it also holds for the driven SS-OCT record):
%   sigma_phi^2 = var(phi(t+1) - 2 phi(t) + phi(t-1)) / 6
% and, for the null SD-OCT record, also the plain detrended SD over 9 ms.
% Displacement noise = sigma_phi * lambda0 / (4 pi n), n = 1.40 (gelatin) / 1.39 (silicone).
% SNR = surface power / median power of the deepest 20 % of rows.
% Axial PSF: 8x zero-padded FFT, FWHM of the surface peak (mean over A-lines,
% peak-aligned), in air and in the sample. Spectral FWHM of the SD-OCT source
% from the mean raw spectrum (theoretical Gaussian l_c = 2 ln2/pi lambda0^2/dlambda).
% Lateral resolution (SD-OCT): Gaussian beam, D = 4 mm on the LSM04 (f = 54 mm).
% Output: Manuscript_JBO_Inputs/System_Performance.csv
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); SD = fullfile(L,'SD-OCT-1310nm'); TW = fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)');
addpath(fullfile(SD,'Codes','SDOCT_Pipeline')); addpath(fullfile(TW,'Codes','MultimerMB_Pipeline'));
Rows = {};
%% SD-OCT
f = fullfile(SD,'Data','Data 26-11-2026','MB_S0_Null_Cal_280us','MB07_S0_null_280us_2mer.bin');
[Hdr, hB] = SDOCT_ReadBinHeader(f); Cal = SDOCT_Calibration(Hdr,'Reverse',true,'Dispersion',false);
sh = Hdr.planned_shape(:)'; nB = sh(1); nA = sh(2); M = sh(3); nS = sh(4);
m = memmapfile(f,'Offset',hB,'Format',{'uint16',[nS M nA nB],'raw'});
R = double(reshape(m.Data.raw(:,:,:,1), nS, [])); DC = median(R(:,1:7:end),2);
% source spectrum (camera pixels are linear in wavelength)
sp = DC - min(DC); sp = smoothdata(sp,'gaussian',15); h = sp >= max(sp)/2; lam = Cal.lambda_nm(:);
dl = abs(lam(find(h,1,'last')) - lam(find(h,1,'first'))); l0 = sum(lam.*sp)/sum(sp);
lc_th = 2*log(2)/pi*(l0*1e-3)^2/(dl*1e-3);                 % um, in air
[sig, snr, fw, sigDet] = sysMeasure(@(Rx) fft((Cal.Win.*Cal.Phase).*(Cal.W*(Rx - DC)), 8*nS), R, M, nA, Cal.dz_air_um/8, true);
n = 1.40; Ts = 20e-6;
Rows(end+1,:) = sysRow('SD-OCT 1310 nm, 50 kHz', Cal.lambda_c_nm, n, Ts, Cal.dz_air_um, sig, snr, fw, sigDet, dl, lc_th, 4*1.31*54e3/(pi*4e3));
%% SS-OCT (Twin)
f = fullfile(TW,'2026-11-25_MB_Multimeridian_Experiments','Data','Q1_Accepted','PC_QH_285us_3c_1Vpp_450_50_100_OCE_16_30_12_12_r1.bin');
[SI, hB] = MMB_ReadBinHeader(f); nS = SI.samples_in_Aline; nA = SI.Alines_in_Bframe; nP = SI.Bframes_in_3Dscan;
m = memmapfile(f,'Offset',hB,'Format',{'uint16',[nS nA nP*SI.No_3Dscans],'raw'});
R = double(reshape(m.Data.raw(:,:,1:nP), nS, [])); DC = median(R(:,1:7:end),2); hk = hann(nS);
[sig, snr, fw] = sysMeasure(@(Rx) fft(hk.*(Rx - DC), 8*nS), R, nA, nP, 7.1/8, false);
Rows(end+1,:) = sysRow('SS-OCT 1300 nm, 200 kHz', 1300, 1.39, 5e-6, 7.1, sig, snr, fw, NaN, NaN, NaN, NaN);
T = cell2table(Rows,'VariableNames',{'System','lambda0_nm','n','Ts_us','pixel_air_um','sigma_phi_med_mrad','sigma_phi_p25_mrad','sigma_phi_p75_mrad', ...
    'sigma_disp_med_nm','sigma_vel_med_mm_s','SNR_med_dB','sigma_phi_theory_at_SNRmed_mrad','sigma_phi_detrended_null_mrad','axial_FWHM_air_um','axial_FWHM_sample_um', ...
    'source_FWHM_nm','axial_theory_air_um','lateral_1e2_diam_um','vmax_wrap_mm_s'});
disp(T); writetable(T, fullfile(SD,'Manuscript_JBO_Inputs','System_Performance.csv'));

function [sig, snr, fw, sigDet] = sysMeasure(fftfun, R, M, nPos, dzp, isNull)
% R: [nS x (M*nPos)] raw spectra, time (M) fastest. fftfun returns [8nS x N].
nPad = size(fftfun(R(:,1)),1); zmax = round(nPad/2*0.6); zmin = round(20*8);
sig = nan(nPos,1); snr = sig; sigDet = sig; Pk = [];
for p = 1:nPos
    F = fftfun(R(:,(p-1)*M + (1:M))); F = F(1:zmax,:);
    P = mean(abs(F).^2,2); [~, z] = max(P(zmin:end)); z = z + zmin - 1;
    noise = median(P(round(0.8*zmax):zmax)); snr(p) = 10*log10(P(z)/noise);
    ph = unwrap(angle(F(z,:)));
    d2 = ph(3:end) - 2*ph(2:end-1) + ph(1:end-2); sig(p) = std(d2)/sqrt(6);
    if isNull, sigDet(p) = std(detrend(ph)); end
    if z > 40 && z < zmax-40, Pk = [Pk P(z-40:z+40)/P(z)]; end %#ok<AGROW>
end
pm = mean(Pk,2); x = (-40:40)'*dzp; hh = pm >= 0.5; i1 = find(hh,1,'first'); i2 = find(hh,1,'last');
xl = interp1(pm(i1-1:i1), x(i1-1:i1), 0.5); xr = interp1(pm(i2:i2+1), x(i2:i2+1), 0.5);
fw = xr - xl;            % FWHM of the intensity PSF, air
if ~isNull, sigDet = []; end
end

function r = sysRow(name, l0, n, Ts, dz, sig, snr, fw, sigDet, dl, lc, lat)
q = prctile(sig,[25 50 75]); sm = median(snr);
r = {name, l0, n, Ts*1e6, dz, 1e3*q(2), 1e3*q(1), 1e3*q(3), q(2)*l0/(4*pi*n), q(2)*l0*1e-6/(4*pi*n)/Ts*1e3*1e-3, sm, ...
     1e3/sqrt(10^(sm/10)), 1e3*median(sigDet,'omitnan'), fw, fw/n, dl, lc, lat, l0*1e-6/(4*n*Ts)};
end
