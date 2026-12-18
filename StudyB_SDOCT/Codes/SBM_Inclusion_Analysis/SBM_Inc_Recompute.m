function O = SBM_Inc_Recompute(Q, varargin)
% Author: Estéfano Machado Ferrer, 17-12-2026
% Recomputes phasor and 2D PG / PG-TV maps of one SBM run from the saved,
% bulk-compensated lag-1 motion (Results_SBM.mat), at the exact bin N_P.
%   'RevOffset' : extra A-line periods added to the acquisition time of the
%                 reverse (odd, 0-based) B-lines (row-banding test)
%   'Lag'       : record shift [A-lines] applied to all lines (galvo lag;
%                 shifts forward and reverse lines in opposite x directions)
%   'Grid'      : 'native' (N_A x N_A, as the pipeline: 11 px = 0.38 mm) or
%                 'matched' (100 x 100, as the simulations: 11 px = 1.3 mm,
%                 x is averaged over 5 A-lines before decimation)
%   'DF'        : outward directional filter;  'PG' : compute speed maps
p = inputParser;
addParameter(p, 'RevOffset', 0); addParameter(p, 'Lag', 0);
addParameter(p, 'Grid', 'matched'); addParameter(p, 'DF', false); addParameter(p, 'PG', true);
parse(p, varargin{:}); o = p.Results;
S = Q.Info.SBM; nB = S.Cfg.nBscans; nA = S.Cfg.nAscans; nF = S.Cfg.nFrames; NP = S.Cfg.nPeriods;
w = 2*pi/S.P;                                            % rad per A-line
V = double(Q.SurfMotion); V = V - mean(V, 2, 'omitnan');
h = (2/nF)*sum(V .* exp(-1j*2*pi*NP*(0:nF-1)/nF), 2);    % [Nper x 1]
idx = flipud(S.PixelIdx) + o.Lag; idx = min(max(idx, 1), numel(h));
rev = flipud(mod((0:nB-1)', 2) == 1);                    % y ascending, as the maps
phi = flipud(S.PhiAcq) + w*o.Lag + pi*NP/nF + w*o.RevOffset*rev;
U = reshape(h(idx), nB, nA) .* exp(-1j*phi);
bad = Q.needle | ~isfinite(U); U(bad) = NaN;
O.U = U; O.rev = rev; O.RowCoh = rowCoh(U);
Um = U; Um(~isfinite(U)) = 0; D = Um(2:end-1,:).*conj(Um(1:end-2,:) + Um(3:end,:));
r = rev(2:end-1);
O.RevPhase_Alines = (angle(sum(D(r,:), 'all')) - angle(sum(D(~r,:), 'all')))/2/w;  % residual fwd/rev offset
if ~o.PG, return; end
C = Q.Info.Cfg; src = Q.Info.Source_mm; x = Q.x_mm; y = Q.y_mm;
if o.DF
    U = SBM_DirectionalFilterOutward2D(U, x, y, src, 'NSectors', C.DF.NSectors, ...
        'SigmaKappaRel', C.DF.SigmaKappaRel, 'PadFactor', C.DF.PadFactor);
end
if strcmp(o.Grid, 'matched')
    Us = movmean(U, 5, 2, 'omitnan'); Us(bad) = NaN;
    ix = round(linspace(1, nA, 100)); U = Us(:, ix); x = x(ix);
    x = linspace(x(1), x(end), 100);
end
[Uq, xq, yq] = SBM_InterpolateSquare(U, x, y, C.PG.InterpMethod, C.PG.GridMin);
ws = warning('off', 'all');
R = OCE_PG2D(Uq, xq, yq, 1/Q.Info.T_SBM, Q.Info.f_exc, 'InputIsPhasor', true, 'KernelSize_px', C.PG.KernelSize_px, ...
    'R2Threshold', C.PG.R2Threshold, 'SpeedLimits', C.PG.SpeedLimits, 'MuTVRel', C.PG.MuTVRel, ...
    'TVIterations', C.PG.TVIterations, 'Verbose', false);
warning(ws);
near = SBM_NeedleMask(xq, yq, src, C.NeedleRadius_mm);
O.PG = R.Elastogram_2DPG_Masked; O.TV = R.Elastogram_2DPG_TV_Masked; O.PG(near) = NaN; O.TV(near) = NaN;
O.x = xq; O.y = yq;
end

function c = rowCoh(U)
P = U(1:end-1,:).*conj(U(2:end,:)); c = abs(mean(P(:), 'omitnan'))/mean(abs(U(:)).^2, 'omitnan');
end
