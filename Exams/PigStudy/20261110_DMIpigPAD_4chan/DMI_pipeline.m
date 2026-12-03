%% DMI_pipeline.m
% 2H multi-echo (SSFP/GRE) DMI:
%   twix k-space -> images -> coil combine -> B0 correction (1H GRE field map)
%   -> IDEAL (hierarchical, Tsao & Jiang) -> overlay on 1H DICOM
%
% Works for 2D and 3D (Par dimension). Geometry (field map -> DMI grid,
% DMI -> 1H DICOM) is done in patient coordinates from twix / DICOM headers.
%
% Needs on path: mapVBVD, ISMRM fat-water toolbox
%   (fw_i2cm0c_3pluspoint_tsaojiang), optionally psd_denoise / fft2c / ifft2c
%
% Jie Xiang, Yale MRRC  (restructured version, untested -> debug step by step)

clear; close all; clc

% ===================== 0. CONFIG =====================
foldername = 'F:\CVData\DMI\20261110_DMIpigPAD_4chan\';
cfg.dmiFile  = [foldername,'meas_MID00183_FID10776_DMI_bSSFP_240.dat'];
cfg.fmFile   = [foldername,'meas_MID00166_FID10759_gre_field_mapping.dat'];
cfg.anatFile = [foldername,'OUTIM0003.dcm'];
cfg.outFile  = 'DMI_result.mat';

% --- k-space / recon ---
cfg.rep        = 1;            % repetition to reconstruct
cfg.sumPhs     = true;         % sum cardiac phases (Phs dim)
cfg.fermi      = [0.45 20];    % [cutoff steepness], [] = off
cfg.zf         = [2 2 1];      % zero-fill factors [readout phase partition]
cfg.removeOS   = true;         % crop 2x readout oversampling
cfg.coilComb   = 'toolbox';       % 'sens' = own TE-independent weights, 'toolbox' = pass all coils
cfg.sensSmooth = 5;            % smoothing kernel (pixels) for coil sensitivity estimate
cfg.usePSD     = false;        % your psd_denoise (needs fft2c/ifft2c)

% --- field map ---
cfg.useFieldmap = true;
cfg.fmEchoes    = [1 2];
cfg.fmSmooth    = 3;           % complex smoothing of phase difference, 0 = off
cfg.fmMaskFrac  = 0.05;        % set B0 = 0 where |img| < frac*max

% --- IDEAL ---
cfg.ppmCarrier = 4.8;          % carrier on water
cfg.species    = {'water',4.8; 'fat/lactate',1.3; 'glucose',3.8};   % name, ppm
cfg.T2starCorr = 0;            % 0 = no common-R2* amplitude correction

% --- geometry / overlay ---
cfg.signs      = [1 1 1];      % array index direction vs physical [R P S]; calibrate once
cfg.calibSigns = false;        % true = show 4 in-plane sign options and stop
cfg.ovScale    = 0.8;          % color max = ovScale * max over all maps
cfg.ovThresh   = 0; %0.15;          % transparent below this fraction

gyro1H = 42.577478518;  gyro2H = 6.535902854;   % MHz/T

% ===================== 1. DMI: k-space -> images =====================
[kD, twD]   = readKspace(cfg.dmiFile, cfg.sumPhs, cfg.rep);   % [Col Lin Par Cha Eco]
[kD, voxD]  = prepKspace(kD, twD);                            % full centered matrix, voxel size (mm)
[imgD, voxD]= kspace2img(kD, voxD, cfg);                      % [Nr Np Nz Nc Ne]
geoD = twixGeom(twD);
[Nr, Np, Nz, Nc, Ne] = size(imgD);
TE  = cell2mat(twD.hdr.MeasYaps.alTE(1:Ne)) * 1e-6;          % s
f0D = twD.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1}.lFrequency;   % Hz
fprintf('DMI: %d x %d x %d, %d coils, %d echoes, f0 = %d Hz\n', Nr, Np, Nz, Nc, Ne, f0D);
fprintf('     voxel = %.1f x %.1f x %.1f mm\n', voxD);

% ===================== 2. coil combination =====================
switch cfg.coilComb
    case 'sens',    imgC = coilCombine(imgD, cfg.sensSmooth);   % [Nr Np Nz 1 Ne]
    case 'toolbox', imgC = imgD;                                % combined inside IDEAL
end

if cfg.usePSD && size(imgC,4) == 1
    for e = 1:Ne
        for z = 1:Nz
            imgC(:,:,z,1,e) = fft2c(psd_denoise(ifft2c(imgC(:,:,z,1,e))));
        end
    end
end

figure('Name','DMI echoes'); tiledlayout(2,Ne,'TileSpacing','compact');
zc = ceil(Nz/2);
for e = 1:Ne, nexttile(e);    imagesc(abs(sum(imgC(:,:,zc,:,e),4)));   axis image off; title(sprintf('TE %.2f ms',TE(e)*1e3)); end
for e = 1:Ne, nexttile(Ne+e); imagesc(angle(sum(imgC(:,:,zc,:,e),4))); axis image off; end

% ===================== 3. B0 map (1H GRE) -> 2H Hz on DMI grid =====================
fmapD = zeros(Nr, Np, Nz);
if cfg.useFieldmap
    [kF, twF]    = readKspace(cfg.fmFile, true, 1);
    [kF, voxF]   = prepKspace(kF, twF);
    cfgF = cfg; cfgF.fermi = []; cfgF.zf = [1 1 1];
    [imgF, voxF] = kspace2img(kF, voxF, cfgF);
    geoF = twixGeom(twF);
    TEF  = cell2mat(twF.hdr.MeasYaps.alTE(cfg.fmEchoes)) * 1e-6;
    f0F  = twF.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1}.lFrequency;

    % coil-combined phase difference (robust vs averaging per-coil maps)
    z12 = sum(conj(imgF(:,:,:,:,cfg.fmEchoes(1))) .* imgF(:,:,:,:,cfg.fmEchoes(2)), 4);
    if cfg.fmSmooth > 0, z12 = boxSmooth(z12, cfg.fmSmooth); end
    f1H = angle(z12) / (2*pi*diff(TEF));                       % Hz rel. 1H carrier
    mag = sqrt(sum(abs(imgF(:,:,:,:,cfg.fmEchoes(1))).^2, 4));
    f1H(mag < cfg.fmMaskFrac*max(mag(:))) = 0;

    % to 2H, relative to the DMI carrier
    f2H = f1H*gyro2H/gyro1H + (f0F*gyro2H/gyro1H - f0D);

    fmapD = resampleTwix(f2H, geoF, voxF, [Nr Np Nz], geoD, voxD, cfg.signs);

    figure('Name','B0'); tiledlayout(1,2,'TileSpacing','compact');
    nexttile; imagesc(f1H(:,:,ceil(end/2))); axis image off; colorbar; title('B0 1H [Hz]');
    nexttile; imagesc(fmapD(:,:,zc));        axis image off; colorbar; title('B0 2H on DMI grid [Hz]');

    imgC = imgC .* exp(-1i*2*pi*fmapD .* reshape(TE,1,1,1,1,[]));
end

% ===================== 4. geometry sign calibration (once, phantom) =====================
if cfg.calibSigns
    ref = {sqrt(sum(abs(imgC(:,:,:,:,1)).^2, 4))};
    figure('Name','sign calibration'); tiledlayout(2,2,'TileSpacing','compact');
    for sR = [1 -1]
        for sP = [1 -1]
            c = cfg; c.signs = [sR sP cfg.signs(3)]; c.species = {'ref',0}; c.noFigure = true;
            [m1H, A] = overlayOn1H(ref, cfg.anatFile, geoD, voxD, c);
            nexttile; showOverlay(A, m1H{1}, max(m1H{1}(:))*cfg.ovScale, cfg.ovThresh);
            title(sprintf('signs = [%d %d %d]', c.signs));
        end
    end
    return
end

% ===================== 5. IDEAL =====================
data.images = single(imgC);                     % [Nr Np Nz Ncoil Ne]
data.TE = TE(:).';
data.FieldStrength = f0D/1e6/42.576;            % toolbox uses 42.576 MHz/T internally
data.PrecessionIsClockwise = 1;

algo = struct;
for s = 1:size(cfg.species,1)
    algo.species(s).name      = cfg.species{s,1};
    algo.species(s).frequency = cfg.species{s,2} - cfg.ppmCarrier;
    algo.species(s).relAmps   = 1;
end
algo.AssumeSinglePeakAsWater = 0;
algo.MinFractSizeToDivide    = 0.01;
algo.MaxNumDiv               = 7;
algo.CorrectAmpForT2star     = cfg.T2starCorr;

outParams = fw_i2cm0c_3pluspoint_tsaojiang(data, algo);
nS   = numel(algo.species);
maps = arrayfun(@(s) abs(double(outParams.species(s).amps)), 1:nS, 'uni', 0);

figure('Name','IDEAL'); tiledlayout(1,nS+1,'TileSpacing','compact');
for s = 1:nS, nexttile; imagesc(maps{s}(:,:,zc)); axis image off; colorbar; title(cfg.species{s,1}); end
nexttile; imagesc(abs(outParams.fiterror(:,:,zc))); axis image off; colorbar; title('fit error');

% ===================== 6. overlay on 1H =====================
[maps1H, A] = overlayOn1H(maps, cfg.anatFile, geoD, voxD, cfg);

save(cfg.outFile, 'cfg', 'outParams', 'maps', 'maps1H', 'A', 'geoD', 'voxD', 'TE', 'fmapD');
fprintf('Saved %s\n', cfg.outFile);


%%
% opts.crop  = [80 260 60 240];   % based on 1H
opts.ratio = [2 3];             % lactate/gluc ratio
opts.thresh = 0.25; opts.alpha = 0.7;
filesname  = {'DMI_resultc1.mat','DMI_resultc2.mat','DMI_result.mat'};
labels = {'Baseline','60 min','120 min'};
compareDMItimepoints(filesname, labels, opts);

%% =====================================================================
%%                          LOCAL FUNCTIONS
%% =====================================================================

function [k, tw] = readKspace(file, sumPhs, rep)
% -> k [Col Lin Par Cha Eco], averages averaged by mapVBVD
tw = mapVBVD(file);
if iscell(tw), tw = tw{end}; end
tw.image.flagRemoveOS  = false;
tw.image.flagDoAverage = true;                 % average Ave dim while reading
k = tw.image(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:,:); % Col Cha Lin Par Sli Ave Phs Eco Rep Set Seg ...
k = sum(k, 11);                                % segments
if sumPhs, k = sum(k, 7); else, k = k(:,:,:,:,:,:,1,:,:,:,:); end
k = k(:,:,:,:,1,1,1,:,rep,1,1);
sz = size(k); sz(end+1:8) = 1;
k = reshape(k, sz([1 2 3 4 8]));               % Col Cha Lin Par Eco
k = permute(k, [1 3 4 2 5]);                   % Col Lin Par Cha Eco
end

function [k, vox] = prepKspace(k, tw)
% place k-space center at N/2+1 of the full matrix; voxel size in mm
my = tw.hdr.MeasYaps; ks = my.sKSpace; sl = getSlice(my);
Ncol = size(k,1);
Nlin = ks.lPhaseEncodingLines;
k = padCenter(k, 2, Nlin, tw.image.centerLin(1));
Npar = 1;
if size(k,3) > 1
    Npar = ks.lPartitions;
    k = padCenter(k, 3, Npar, tw.image.centerPar(1));
end
pOS = getf(ks, 'dPhaseOversamplingForDialog');
sOS = getf(ks, 'dSliceOversamplingForDialog');
vox = [2*sl.dReadoutFOV/Ncol, sl.dPhaseFOV*(1+pOS)/Nlin, sl.dThickness*(1+sOS)/Npar];
end

function k = padCenter(k, dim, Nfull, c)
% put sample index c at floor(Nfull/2)+1 along dim (zero padding / shifting)
N = size(k, dim); shift = floor(Nfull/2) + 1 - c;
if N == Nfull && shift == 0, return; end
sz = size(k); sz(end+1:5) = 1; sz(dim) = Nfull;
out = zeros(sz, 'like', k);
idx = (1:N) + shift; ok = idx >= 1 & idx <= Nfull;
S = repmat({':'}, 1, 5); T = S;
S{dim} = find(ok); T{dim} = idx(ok);
out(T{:}) = k(S{:});
k = out;
end

function [img, vox] = kspace2img(k, vox, cfg)
[Nx, Ny, Nz, ~, ~] = size(k);
if ~isempty(cfg.fermi)
    [a, b, c] = ndgrid(1:Nx, 1:Ny, 1:Nz);
    r = sqrt((abs(a-Nx/2)/Nx).^2 + (abs(b-Ny/2)/Ny).^2 + (Nz>1)*(abs(c-Nz/2)/Nz).^2);
    k = k .* (1 ./ (1 + exp((r - cfg.fermi(1)) * cfg.fermi(2))));
end
zf = cfg.zf; if Nz == 1, zf(3) = 1; end
N0 = [Nx Ny Nz];
for d = 1:3
    if zf(d) > 1, k = padCenter(k, d, N0(d)*zf(d), floor(N0(d)/2)+1); end
end
vox = vox ./ zf;
img = k;
for d = 1:3
    if size(img, d) > 1
        img = fftshift(fft(ifftshift(img, d), [], d), d);   % forward FFT = your fft2c convention
    end
end
img = img / sqrt(numel(img(:,:,:,1,1)));
if cfg.removeOS
    n = size(img,1); img = img(round(n/4)+1:round(3*n/4), :, :, :, :);   % voxel size unchanged
end
end

function c = coilCombine(img, n)
% same complex weights for all TEs (keeps chemical-shift phase evolution)
ref = img(:,:,:,:,1);
if n > 0, ref = boxSmooth(ref, n); end
w = conj(ref) ./ (sqrt(sum(abs(ref).^2, 4)) + eps);
c = sum(w .* img, 4);
end

function x = boxSmooth(x, n)
ker = ones(n, n, min(n, size(x,3))); ker = ker / sum(ker(:));
x = convn(x, ker, 'same');
end

% ---------------- geometry ----------------
function sl = getSlice(my)
sl = my.sSliceArray.asSlice; if iscell(sl), sl = sl{1}; else, sl = sl(1); end
end

function v = getf(s, f, g)
v = 0;
if nargin == 2
    if isfield(s, f), v = s.(f); end
elseif isfield(s, f) && isfield(s.(f), g)
    v = s.(f).(g);
end
end

function geo = twixGeom(tw)
sl = getSlice(tw.hdr.MeasYaps);
geo.pos = [getf(sl,'sPosition','dSag'); getf(sl,'sPosition','dCor'); getf(sl,'sPosition','dTra')];
gs = [getf(sl,'sNormal','dSag'); getf(sl,'sNormal','dCor'); getf(sl,'sNormal','dTra')];
[geo.gp, geo.gr, geo.gs] = calcPRS(gs, getf(sl,'dInPlaneRot'));
end

function [gp, gr, gs] = calcPRS(gs, phi)
% Siemens: phase / readout direction from slice normal + in-plane rotation
gs = gs(:) / norm(gs);
o = find(abs(gs) == max(abs(gs)), 1, 'last');      % 1 sag, 2 cor, 3 tra
switch o
    case 1, gp = [-gs(2);  gs(1); 0];
    case 2, gp = [ gs(2); -gs(1); 0];
    case 3, gp = [0;  gs(3); -gs(2)];
end
gp = gp / norm(gp);
gr = cross(gs, gp);
if phi ~= 0
    gp = cos(phi)*gp - sin(phi)*gr;
    gr = cross(gs, gp);
end
end

function P = idx2pat(geo, vox, sz, s, I, J, K)
c = floor(sz/2) + 1;
P = geo.pos + geo.gr*((I(:).'-c(1))*vox(1)*s(1)) ...
            + geo.gp*((J(:).'-c(2))*vox(2)*s(2)) ...
            + geo.gs*((K(:).'-c(3))*vox(3)*s(3));
end

function [I, J, K] = pat2idx(geo, vox, sz, s, P)
c = floor(sz/2) + 1; d = P - geo.pos;
I = (geo.gr.'*d) / (vox(1)*s(1)) + c(1);
J = (geo.gp.'*d) / (vox(2)*s(2)) + c(2);
K = (geo.gs.'*d) / (vox(3)*s(3)) + c(3);
end

function v = sampleVol(V, I, J, K)
if size(V,3) > 1, v = interp3(V, J, I, K, 'linear', 0);
else,             v = interp2(V, J, I, 'linear', 0);      % 2D: ignore through-plane
end
end

function out = resampleTwix(src, geoS, voxS, szT, geoT, voxT, s)
szT(end+1:3) = 1;
[I, J, K] = ndgrid(1:szT(1), 1:szT(2), 1:szT(3));
P = idx2pat(geoT, voxT, szT, s, I, J, K);
szS = size(src); szS(end+1:3) = 1;
[Is, Js, Ks] = pat2idx(geoS, voxS, szS, s, P);
if szS(3) == 1
    fprintf('Field map 2D: mean through-plane offset to DMI voxels %.1f mm\n', mean(abs(Ks-1))*voxS(3));
end
out = reshape(sampleVol(src, Is, Js, Ks), szT);
end

function g = dcmGeom(info)
if isfield(info, 'ImagePositionPatient')
    ipp = info.ImagePositionPatient; iop = info.ImageOrientationPatient; ps = info.PixelSpacing;
else                                                 % enhanced multi-frame, frame 1
    fr = info.PerFrameFunctionalGroupsSequence.Item_1;
    sh = info.SharedFunctionalGroupsSequence.Item_1;
    ipp = fr.PlanePositionSequence.Item_1.ImagePositionPatient;
    if isfield(fr,'PlaneOrientationSequence'), s = fr; else, s = sh; end
    iop = s.PlaneOrientationSequence.Item_1.ImageOrientationPatient;
    if isfield(fr,'PixelMeasuresSequence'), s = fr; else, s = sh; end
    ps = s.PixelMeasuresSequence.Item_1.PixelSpacing;
end
g.ipp = ipp(:); g.r = reshape(iop(1:3),3,1); g.c = reshape(iop(4:6),3,1); g.ps = ps(:);
end

% ---------------- overlay ----------------
function [maps1H, A] = overlayOn1H(maps, anatFile, geoD, voxD, cfg)
info = dicominfo(anatFile);
A = double(squeeze(dicomread(info))); if ndims(A) == 3, A = A(:,:,1); end
g = dcmGeom(info);
[cc, rr] = meshgrid(0:size(A,2)-1, 0:size(A,1)-1);
P = g.ipp + g.r*(cc(:).'*g.ps(2)) + g.c*(rr(:).'*g.ps(1));      % 1H pixels in mm
szD = size(maps{1}); szD(end+1:3) = 1;
[I, J, K] = pat2idx(geoD, voxD, szD, cfg.signs, P);
if szD(3) == 1
    fprintf('1H plane offset from DMI slice: %.1f mm\n', mean(abs(K-1))*voxD(3));
end
maps1H = cellfun(@(m) reshape(sampleVol(m, I, J, K), size(A)), maps, 'uni', 0);
if isfield(cfg, 'noFigure') && cfg.noFigure, return; end
vmax = cfg.ovScale * max(cellfun(@(x) max(x(:)), maps1H));
figure('Name','DMI overlay'); tiledlayout(1, numel(maps), 'TileSpacing', 'compact');
for i = 1:numel(maps)
    nexttile; showOverlay(A, maps1H{i}, vmax, cfg.ovThresh); title(cfg.species{i,1});
end
end

function showOverlay(A, B, vmax, thr)
imshow(repmat(mat2gray(A).^0.7, [1 1 3])); hold on
Bn = min(B / vmax, 1);
h = imshow(Bn, [0 1]); colormap(gca, jet); colorbar
set(h, 'AlphaData', Bn .* (Bn > thr)); hold off
end
