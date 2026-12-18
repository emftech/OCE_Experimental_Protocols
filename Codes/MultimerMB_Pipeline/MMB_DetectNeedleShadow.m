function [shadow, Info] = MMB_DetectNeedleShadow(Bmode_IntLog, BorderIdx, Geom, Source_mm, varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 26-11-2026
%
% MMB_DetectNeedleShadow
%
% Per-acquisition detection of the needle SHADOW in a Multimeridian MB-mode
% acquisition. The needle runs above the phantom from the tip outwards, so
% the A-lines that pass through it see little light below the surface: the
% structural intensity just under the detected surface drops by ~10-15 dB
% along a wedge that starts at the tip and reaches the edge of the field of
% view. Those positions carry phase noise, not the wave.
%
% Detection (no hard-coded geometry):
%   1. I(c) = mean B-mode [dB] over Border(c) + (DepthWin_px) for every
%      lateral position c;
%   2. reference I_ref(r) = median of I over all meridians in radial bins
%      of RadialBin_mm (the intensity changes with r because of the focus);
%   3. candidates: I - I_ref < -max(ZThr * 1.4826 MAD, MinDrop_dB);
%   4. per meridian: close gaps of <= GapClose_pos positions, drop runs
%      shorter than MinRun_pos positions;
%   5. en face connectivity (raster of PixelSize_mm): keep only the
%      clusters that reach within StartRadius_mm of the needle tip
%      (Source_mm), i.e. the shadow that grows out of the needle;
%   6. dilate along each meridian by +-Dilate_pos positions.
%
% Inputs:
%   Bmode_IntLog : [nZ x nPos*nMer] B-mode [dB] (acquisition order)
%   BorderIdx    : [nPos*nMer x 1] surface index (Border.Idx)
%   Geom         : struct from OCE_MB_MeridianGeometry
%   Source_mm    : [x0 y0] needle tip (Info.Source_mm)
% Output:
%   shadow : [nPos*nMer x 1] logical, true = needle shadow
%   Info   : struct with the intensity, reference, deficit, thresholds
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = inputParser;
addParameter(p, 'DepthWin_px', 5:60);
addParameter(p, 'RadialBin_mm', 0.5);
addParameter(p, 'ZThr', 3.5);
addParameter(p, 'MinDrop_dB', 4);
addParameter(p, 'GapClose_pos', 2);
addParameter(p, 'MinRun_pos', 4);
addParameter(p, 'PixelSize_mm', 0.3);
addParameter(p, 'StartRadius_mm', 2.5);
addParameter(p, 'Dilate_pos', 2);
parse(p, varargin{:});
o = p.Results;

nPos = Geom.nPosPerMer; nMer = Geom.nMer; nTot = nPos*nMer;
nZ = size(Bmode_IntLog, 1);
bI = round(BorderIdx(:));

% 1. structural intensity just below the surface
I = nan(nTot, 1);
for c = 1:nTot
    if isfinite(bI(c))
        z = bI(c) + o.DepthWin_px;
        z = z(z >= 1 & z <= nZ);
        if ~isempty(z), I(c) = mean(Bmode_IntLog(z, c)); end
    end
end

% 2. radial reference
r = Geom.r_mm(:);
edges = 0:o.RadialBin_mm:(max(r) + o.RadialBin_mm);
bin = discretize(r, edges);
Iref = nan(nTot, 1);
for k = unique(bin(isfinite(bin))).'
    in = bin == k & isfinite(I);
    if any(in), Iref(bin == k) = median(I(in)); end
end
d = I - Iref;

% 3. candidates
sig = 1.4826*mad(d(isfinite(d)), 1);
thr = max(o.ZThr*sig, o.MinDrop_dB);
cand = reshape(d < -thr | ~isfinite(I), nPos, nMer);

% 4. per-meridian cleanup
cand = imclose(cand, ones(2*o.GapClose_pos + 1, 1));
cand = bwareaopen(cand, o.MinRun_pos, [0 1 0; 0 1 0; 0 1 0]);   % runs along each meridian only

% 5. en face connectivity, keep clusters that start at the needle
X = Geom.X_mm(:); Y = Geom.Y_mm(:);
h = o.PixelSize_mm; L = Geom.scanLength_mm/2;
gx = -L:h:L; n = numel(gx);
ix = min(max(round((X - gx(1))/h) + 1, 1), n);
iy = min(max(round((Y - gx(1))/h) + 1, 1), n);
Rast = false(n);
Rast(sub2ind([n n], iy(cand(:)), ix(cand(:)))) = true;
Rast = imclose(Rast, strel('disk', 1));   % bridge the meridian spacing near the tip
CC = bwconncomp(Rast, 8);
[GX, GY] = meshgrid(gx, gx);
nearTip = hypot(GX - Source_mm(1), GY - Source_mm(2)) < o.StartRadius_mm;
keepR = false(n);
for k = 1:CC.NumObjects
    if any(nearTip(CC.PixelIdxList{k})), keepR(CC.PixelIdxList{k}) = true; end
end
keep = reshape(cand(:) & keepR(sub2ind([n n], iy, ix)), nPos, nMer);

% 6. dilation along each meridian
shadow = imdilate(keep, ones(2*o.Dilate_pos + 1, 1));
shadow = shadow(:);

Info = struct('Intensity_dB', I, 'Reference_dB', Iref, 'Deficit_dB', d, ...
    'Threshold_dB', thr, 'Sigma_dB', sig, 'Candidates', cand(:), ...
    'nShadow', nnz(shadow), 'Params', o);
end
