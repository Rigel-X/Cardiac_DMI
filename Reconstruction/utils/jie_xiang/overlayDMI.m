function [maps1H, A, orient] = overlayDMI(maps, anatFile, dmiRef, opts)
% overlayDMI  Overlay DMI metabolite maps on a 1H anatomical DICOM,
%             aligned by DICOM position/orientation (patient coordinates).
%
%   [maps1H, A, orient] = overlayDMI({img1,img2,img3}, anatFile, dmiRef, opts)
%
%   maps     : cell array of metabolite maps, each 2D [Nx,Ny] or 3D [Nx,Ny,Nz]
%              (your recon output, e.g. abs(outParams.species(i).amps))
%   anatFile : one 1H DICOM file (the slice you want as background)
%   dmiRef   : scanner-reconstructed DICOM of the SAME DMI series, used only
%              for its geometry. Either one file, or a folder (3D: one file
%              per partition), or one enhanced multi-frame file.
%   opts (optional):
%     .names   : cell of titles             (default {'map1','map2',...})
%     .slice   : partition index for 3D     (default center slice)
%     .cropOS  : crop 2x readout oversampling of your recon (default true)
%     .orient  : [k flip] = rot90(.,k) then fliplr if flip. [] = auto-detect
%                by correlation with the scanner DICOM (default []).
%                Detect once on a phantom, then reuse the returned value.
%     .scale   : color max = scale * max over all maps (default 0.8)
%     .thresh  : overlay transparent below this fraction (default 0.1)
%     .show    : draw figure (default true)
%
%   maps1H   : maps resampled onto the 1H pixel grid (use for ROI analysis)
%   A        : 1H background image
%   orient   : orientation used (pass back as opts.orient next time)

if ~iscell(maps), maps = {maps}; end
if nargin < 4, opts = struct; end
nM = numel(maps);
opts = setdef(opts, 'names',  arrayfun(@(i) sprintf('map%d',i), 1:nM, 'uni', 0));
opts = setdef(opts, 'slice',  ceil(size(maps{1},3)/2));
opts = setdef(opts, 'cropOS', true);
opts = setdef(opts, 'orient', []);
opts = setdef(opts, 'scale',  0.8);
opts = setdef(opts, 'thresh', 0.1);
opts = setdef(opts, 'show',   true);
nz = size(maps{1},3);

% ---- 1) pick slice, magnitude, crop oversampling ----
M = cell(1,nM);
for i = 1:nM
    m = abs(double(maps{i}(:,:,min(opts.slice, size(maps{i},3)))));
    if opts.cropOS
        n = size(m,1); m = m(round(n/4)+1:round(3*n/4), :);
    end
    M{i} = m;
end

% ---- 2) 1H background + geometry ----
infoA = dicominfo(anatFile);
A  = readFrame(infoA, 1);
gA = dcmGeom(infoA, 1);

% ---- 3) DMI geometry from scanner DICOM of the same series ----
[D, gD] = readDmiRef(dmiRef, opts.slice, nz);

% ---- 4) orientation of your recon array vs scanner DICOM ----
orient = opts.orient;
if isempty(orient)
    best = -inf;
    for k = 0:3
        for fl = 0:1
            X = imresize(applyOrient(M{1},[k fl]), size(D));
            cc = corr2(X, D);
            if cc > best, best = cc; orient = [k fl]; end
        end
    end
    fprintf('Auto orientation: rot90 k=%d, fliplr=%d (corr = %.2f)\n', orient, best);
end

% ---- 5) map every 1H pixel into DMI pixel coordinates ----
[cc, rr] = meshgrid(0:size(A,2)-1, 0:size(A,1)-1);
P = gA.ipp + gA.r*(cc(:).'*gA.ps(2)) + gA.c*(rr(:).'*gA.ps(1));   % 3 x N, mm
d = P - gD.ipp;
colD = (gD.r.'*d) / gD.ps(2);
rowD = (gD.c.'*d) / gD.ps(1);
dist = gD.n.'*d;
fprintf('Mean through-plane distance 1H -> DMI plane: %.1f mm\n', mean(abs(dist)));

maps1H = cell(1,nM);
for i = 1:nM
    X = imresize(applyOrient(M{i}, orient), size(D));
    maps1H{i} = reshape(interp2(X, colD+1, rowD+1, 'linear', 0), size(A));
end

% ---- 6) display ----
if opts.show
    vmax = opts.scale * max(cellfun(@(x) max(x(:)), maps1H));
    An = repmat(mat2gray(A).^0.7, [1 1 3]);          % brightened gray, RGB
    figure; tiledlayout(1, nM, 'TileSpacing', 'compact');
    for i = 1:nM
        nexttile; imshow(An); hold on
        B = min(maps1H{i}/vmax, 1);
        h = imshow(B, [0 1]); colormap(gca, jet); colorbar
        set(h, 'AlphaData', B .* (B > opts.thresh));
        title(opts.names{i}); hold off
    end
end
end

% ======================= helpers =======================
function opts = setdef(opts, f, v)
if ~isfield(opts, f) || isempty(opts.(f)), opts.(f) = v; end
end

function X = applyOrient(X, o)
X = rot90(X, o(1));
if o(2), X = fliplr(X); end
end

function X = readFrame(info, f)
X = double(squeeze(dicomread(info)));
if ndims(X) == 3, X = X(:,:,f); end
end

function g = dcmGeom(info, f)
% classic DICOM or enhanced multi-frame (frame f)
if isfield(info, 'ImagePositionPatient')
    ipp = info.ImagePositionPatient;
    iop = info.ImageOrientationPatient;
    ps  = info.PixelSpacing;
else
    fr = info.PerFrameFunctionalGroupsSequence.(sprintf('Item_%d', f));
    sh = info.SharedFunctionalGroupsSequence.Item_1;
    ipp = fr.PlanePositionSequence.Item_1.ImagePositionPatient;
    if isfield(fr, 'PlaneOrientationSequence'), s = fr; else, s = sh; end
    iop = s.PlaneOrientationSequence.Item_1.ImageOrientationPatient;
    if isfield(fr, 'PixelMeasuresSequence'), s = fr; else, s = sh; end
    ps  = s.PixelMeasuresSequence.Item_1.PixelSpacing;
end
g.ipp = ipp(:); g.r = iop(1:3); g.r = g.r(:); g.c = iop(4:6); g.c = g.c(:);
g.n = cross(g.r, g.c); g.ps = ps(:);
end

function [D, g] = readDmiRef(ref, slice, nz)
if isfolder(ref)
    fl = dir(ref); fl = fl(~[fl.isdir]);
    infos = {}; pos = [];
    for j = 1:numel(fl)
        try
            inf = dicominfo(fullfile(ref, fl(j).name));
            gj = dcmGeom(inf, 1);
            infos{end+1} = inf; pos(end+1) = gj.n.'*gj.ipp; %#ok<AGROW>
        catch
        end
    end
    [~, ord] = sort(pos); infos = infos(ord);
    if numel(infos) == nz, k = slice;
    else
        k = ceil(numel(infos)/2);
        warning('DMI DICOM count (%d) ~= Nz (%d); using middle file.', numel(infos), nz);
    end
    D = readFrame(infos{k}, 1); g = dcmGeom(infos{k}, 1);
else
    inf = dicominfo(ref);
    nF = 1; if isfield(inf, 'NumberOfFrames'), nF = double(inf.NumberOfFrames); end
    f = 1; if nF > 1, f = min(slice, nF); end
    D = readFrame(inf, f); g = dcmGeom(inf, f);
end
end
