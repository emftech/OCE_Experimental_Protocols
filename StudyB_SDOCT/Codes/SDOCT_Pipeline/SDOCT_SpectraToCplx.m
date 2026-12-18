function C = SDOCT_SpectraToCplx(raw, Cal, DC_spectrum, zIdx)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 26-11-2026
%
% SDOCT_SpectraToCplx
%
% Raw SD-OCT camera spectra -> complex A-lines (the SD-OCT replacement of
% the FFT step in MMB_ComputeCplx / SBM_FrameCplx):
%   1. background: subtract the median spectrum of the file (DC_spectrum)
%   2. k-linearization: S_k = Cal.W * S
%   3. Hann window along k and dispersion phase exp(-1j(D2q^2+D3q^3))
%   4. FFT along k, keep depth rows zIdx (positive depths, 1..nS/2)
% Multiplying the real fringe by the dispersion phase corrects the
% positive-depth image exactly (the conjugate image, discarded, gets twice
% the dispersion), which is equivalent to the analytic-signal definition
% in the header for the rows kept.
%
% Inputs:
%   raw         : [nS x N] uint16/double camera spectra
%   Cal         : SDOCT_Calibration output
%   DC_spectrum : [nS x 1] background (raw pixel domain)
%   zIdx        : depth rows to keep
% Output:
%   C : complex single [numel(zIdx) x N]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
S = Cal.W*(double(raw) - DC_spectrum);
F = fft((Cal.Win.*Cal.Phase).*S);
C = single(F(zIdx, :));
end
