function [W, Info] = OCE_MB_KNNCubicWeights(Xs, Ys, MerId, Xq, Yq, varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 26-11-2026
%
% OCE_MB_KNNCubicWeights
%
% Linear operator of the k-nearest-neighbour BICUBIC gridding of scattered
% multimeridian samples: value(q) = W(q,:) * samples.
%
% The meridians are treated as rays from the pattern centre. For every
% query point q, the NMer rays closest in angle are taken, and on each the
% KPer VALID samples closest in radius (default 4 x 4 = 16 points, the
% bicubic stencil: cubic along the meridians, cubic across them). A
% complete cubic polynomial in the local polar coordinates (r - rq,
% rq*(theta - thetaq)) (10 terms) is fitted to those points by least
% squares and evaluated at q. Working in (r, theta) keeps the stencil on
% the same radii, which matters for sparse patterns (4 meridians = 45 deg
% gaps) where Euclidean nearest neighbours would mix samples at very
% different radii. Within PolarMinR_mm of the centre the NMer meridians
% closest in Euclidean distance are used with (x - xq, y - yq). Samples
% removed beforehand (needle shadow, NaN) are simply not candidates, so a
% gap is filled from the valid samples on both sides of it and from the
% neighbouring meridians. If the stencil is degenerate (e.g. only two
% meridians, points on two lines) the fit falls back to a quadratic, then a
% linear plane, then inverse-distance weights. The same fallback is used
% when the fit extrapolates (sum of |weights| > LebesgueMax, e.g. at the
% edge of the masked needle disk), so the gridded value can never exceed
% LebesgueMax times the largest neighbouring sample.
%
% Because the geometry is the same for every frame, W is computed once and
% the whole movie is gridded as W * Traces.
%
% Inputs:
%   Xs, Ys : sample positions [mm] (valid samples only)
%   MerId  : meridian index of every sample
%   Xq, Yq : query positions [mm] (any shape; used as vectors)
% Options:
%   'NMer' (4), 'KPer' (4), 'CondMax' (1e8), 'LebesgueMax' (2),
%   'Center_mm' ([0 0]), 'PolarMinR_mm' (1)
% Outputs:
%   W    : sparse [numel(Xq) x numel(Xs)]
%   Info : order of the fit used per query (3, 2, 1, 0 = IDW)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = inputParser;
addParameter(p, 'NMer', 4);
addParameter(p, 'KPer', 4);
addParameter(p, 'CondMax', 1e8);
addParameter(p, 'LebesgueMax', 2);   % max sum|w|: bounds the overshoot where the stencil is one-sided
addParameter(p, 'Center_mm', [0 0]);
addParameter(p, 'PolarMinR_mm', 1);
parse(p, varargin{:});
o = p.Results;

Xs = Xs(:); Ys = Ys(:); MerId = MerId(:);
xq = Xq(:); yq = Yq(:);
nQ = numel(xq); nS = numel(Xs);

mers = unique(MerId).';
nM = numel(mers);
nMuse = min(o.NMer, nM);

% Polar description about the pattern centre: every meridian is two RAYS
% (s > 0 and s < 0); the stencil of a query is the NMer rays closest in
% angle and, on each, the KPer valid samples closest in radius. Near the
% centre (r < PolarMinR_mm) the angle is ill defined and the NMer
% meridians closest in Euclidean distance are used instead.
xc = o.Center_mm(1); yc = o.Center_mm(2);
rS = hypot(Xs - xc, Ys - yc); tS = mod(atan2(Ys - yc, Xs - xc), 2*pi);
rQ = hypot(xq - xc, yq - yc); tQ = mod(atan2(yq - yc, xq - xc), 2*pi);
onC = rS < 1e-9;
rayKey = -ones(nS, 1);
for b = mers                                   % ray = meridian + side of the centre
    ib = find(MerId == b & ~onC);
    if isempty(ib), continue; end
    [~, k] = max(rS(ib));
    dirb = [Xs(ib(k)) - xc, Ys(ib(k)) - yc];
    side = ((Xs(ib) - xc)*dirb(1) + (Ys(ib) - yc)*dirb(2)) > 0;
    rayKey(ib) = 2*b + side;
end
rays = unique(rayKey(rayKey >= 0)).';
nR = numel(rays);
rayAng = arrayfun(@(k) angle(sum(exp(1i*tS(rayKey == k)))), rays);   % circular mean
rayAng = mod(rayAng, 2*pi);
nRuse = min(o.NMer, nR);
IdxR = zeros(nQ, nR, o.KPer);
for j = 1:nR
    ib = find(rayKey == rays(j) | onC);
    K = min(o.KPer, numel(ib));
    ii = knnsearch(rS(ib), rQ, 'K', K);
    IdxR(:, j, 1:K) = reshape(ib(ii), nQ, 1, K);
end
dAng = abs(mod(tQ - rayAng + pi, 2*pi) - pi);          % [nQ x nR]
[~, ordR] = sort(dAng, 2);
ordR = ordR(:, 1:nRuse);

% Cartesian stencil (near the centre)
Dm  = inf(nQ, nM);
Idx = zeros(nQ, nM, o.KPer);
for j = 1:nM
    ib = find(MerId == mers(j));
    K = min(o.KPer, numel(ib));
    [ii, dd] = knnsearch([Xs(ib) Ys(ib)], [xq yq], 'K', K);
    Dm(:, j) = dd(:, 1);
    Idx(:, j, 1:K) = reshape(ib(ii), nQ, 1, K);
end
[~, ordM] = sort(Dm, 2);
ordM = ordM(:, 1:nMuse);

rows = cell(nQ, 1); cols = rows; vals = rows;
order = zeros(nQ, 1);
for q = 1:nQ
    if rQ(q) >= o.PolarMinR_mm
        id = reshape(IdxR(q, ordR(q, :), :), [], 1);
        id = unique(id(id > 0));
        u = rS(id) - rQ(q);                                       % along the meridians
        v = (mod(tS(id) - tQ(q) + pi, 2*pi) - pi) * rQ(q);        % across (arc length)
        v(onC(id)) = 0;
    else
        id = reshape(Idx(q, ordM(q, :), :), [], 1);
        id = unique(id(id > 0));
        u = Xs(id) - xq(q); v = Ys(id) - yq(q);
    end
    d = hypot(Xs(id) - xq(q), Ys(id) - yq(q));
    u = u/(max(abs(u)) + eps); v = v/(max(abs(v)) + eps);
    w = [];
    for ord = 3:-1:1
        A = polyBasis(u, v, ord);
        if size(A, 1) < size(A, 2), continue; end
        if rank(A, 1e-6*norm(A)) < size(A, 2) || cond(A) > o.CondMax, continue; end
        c = A \ eye(numel(id));      % least-squares solution operator
        wq = c(1, :).';              % value at the query = constant term
        if sum(abs(wq)) > o.LebesgueMax, continue; end   % extrapolating: lower order
        w = wq;
        order(q) = ord;
        break;
    end
    if isempty(w)                    % inverse distance
        if any(d < 1e-9)
            w = double(d < 1e-9); w = w/sum(w);
        else
            w = 1./d.^2; w = w/sum(w);
        end
    end
    rows{q} = q*ones(numel(id), 1); cols{q} = id; vals{q} = w;
end
W = sparse(vertcat(rows{:}), vertcat(cols{:}), vertcat(vals{:}), nQ, nS);
Info = struct('FitOrder', order, 'NMer', nMuse, 'KPer', o.KPer);
end

function A = polyBasis(u, v, ord)
switch ord
    case 3, A = [ones(size(u)) u v u.^2 u.*v v.^2 u.^3 u.^2.*v u.*v.^2 v.^3];
    case 2, A = [ones(size(u)) u v u.^2 u.*v v.^2];
    case 1, A = [ones(size(u)) u v];
end
end
