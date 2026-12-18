function [Cmap, x0, y0, kBest] = MMB_SourceCoherenceMap(Frames, Geom, fs, f_an, varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 07-10-2026
%
% MMB_SourceCoherenceMap
%
% Coherence of the outward cylindrical-wave model (see MMB_EstimateSource)
% evaluated on a grid of candidate excitation points r0 = (x0, y0):
%
%   C(r0) = max_k | sum_i w_i u_i exp(+j k |r_i - r0|) | / sum_i w_i
%
% Summing the maps of several acquisitions taken WITHOUT moving the needle
% gives a robust, session-wide estimate of the needle position (a single
% acquisition can show two nearly symmetric maxima).
%
% Outputs: Cmap [numel(y0) x numel(x0)], grid vectors x0, y0 [mm] and the
% best k [rad/mm] at every grid point.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = inputParser;
addParameter(p, 'HalfWidth_mm', 3);
addParameter(p, 'Step_mm', 0.1);
addParameter(p, 'kRange_radpermm', [0.2 4]);
addParameter(p, 'MaxPoints', 1500);
addParameter(p, 'MinDist_mm', 0.8);
parse(p, varargin{:});
o = p.Results;

P = OCE_HarmonicPhasor(Frames, 2, fs, f_an);
P = P(:);
X = Geom.X_mm(:); Y = Geom.Y_mm(:);
ok = isfinite(P) & abs(P) > 0;
ok(ok) = abs(P(ok)) > 0.15*prctile(abs(P(ok)), 95);
idx = find(ok);
if numel(idx) > o.MaxPoints
    [~, s] = sort(abs(P(idx)), 'descend');
    idx = idx(s(1:o.MaxPoints));
end
U = P(idx)./abs(P(idx)); W = abs(P(idx)); Xo = X(idx); Yo = Y(idx);
ks = linspace(o.kRange_radpermm(1), o.kRange_radpermm(2), 150);

x0 = -o.HalfWidth_mm:o.Step_mm:o.HalfWidth_mm;
y0 = x0;
Cmap = zeros(numel(y0), numel(x0));
kBest = zeros(size(Cmap));
for ix = 1:numel(x0)
    for iy = 1:numel(y0)
        d = hypot(Xo - x0(ix), Yo - y0(iy));
        use = d >= o.MinDist_mm;
        sc = abs(sum(W(use).*U(use).*exp(1j*d(use)*ks), 1)) / sum(W(use));
        [Cmap(iy, ix), i] = max(sc);
        kBest(iy, ix) = ks(i);
    end
end

end
