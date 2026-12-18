function Cal = SDOCT_Calibration(Hdr, varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 26-11-2026
%
% SDOCT_Calibration
%
% Spectrometer calibration of the SD-OCT 1310 nm (GL2048R camera), from
% the 'calibration' block of the raw-file header. The payload is RAW
% (lambda-linear camera pixels, no dispersion correction), so this builds
% what the Twin OCT did not need (its swept source is k-clocked):
%   * k-linearization: wavelength linear in camera pixel between
%     wavelength_start_nm (pixel 1) and wavelength_end_nm (pixel nS);
%     resampled to a uniform k grid (ascending) with a sparse linear
%     interpolation matrix W (nS x nS), so S_k = W*S_pixel.
%   * dispersion: exp(-1j*(D2 q^2 + D3 q^3)), q = (k-k0)/(Dk/2) in [-1,1]
%     (definition written in the header).
%   * Hann window along k.
%   * axial pixel size dz = pi/(k_max - k_min) in air.
%
% Name-value options:
%   'Reverse'    (false) map pixel 1 to wavelength_end_nm instead
%   'Dispersion' (true)  apply D2/D3 from the header
%   'D2', 'D3'   override the header coefficients [rad]
%   'nS'         number of camera pixels (default hardware.spectral_samples)
% Output Cal: W, Phase (nS x 1 complex), Win, lambda_nm, k_radum, dz_air_um,
%   lambda_c_nm (centre of the k span), nS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = inputParser;
p.addParameter('Reverse', false);
p.addParameter('Dispersion', true);
p.addParameter('D2', Hdr.calibration.dispersion_compensation.d2_rad);
p.addParameter('D3', Hdr.calibration.dispersion_compensation.d3_rad);
p.addParameter('nS', Hdr.hardware.spectral_samples);
p.parse(varargin{:});
o = p.Results;
nS = o.nS;

lam = linspace(Hdr.calibration.k_linearization.wavelength_start_nm, ...
               Hdr.calibration.k_linearization.wavelength_end_nm, nS)';   % [nm]
if o.Reverse, lam = flipud(lam); end
k = 2*pi./(lam*1e-3);                      % [rad/um], one per camera pixel
kq = linspace(min(k), max(k), nS)';        % uniform, ascending

% sparse linear interpolation matrix: S_k(kq) = W * S(k)
[ks, ord] = sort(k);
idx = discretize(kq, ks);
idx(isnan(idx)) = nS - 1;
idx = min(max(idx, 1), nS - 1);
w = (kq - ks(idx))./(ks(idx+1) - ks(idx));
W = sparse([1:nS 1:nS]', [ord(idx); ord(idx+1)], [1-w; w], nS, nS);

q = (kq - mean(kq))/((kq(end) - kq(1))/2);
if o.Dispersion
    Phase = exp(-1j*(o.D2*q.^2 + o.D3*q.^3));
else
    Phase = ones(nS, 1);
end

Cal = struct();
Cal.nS = nS;
Cal.W = W;
Cal.Win = hann(nS);
Cal.Phase = Phase;
Cal.lambda_nm = lam;
Cal.k_radum = kq;
Cal.dz_air_um = pi/(kq(end) - kq(1));
Cal.lambda_c_nm = 2*pi/mean(kq)*1e3;
Cal.Options = o;
end
