%% DMI_pipeline.m
% 2H multi-echo bSSFP DMI:
%   twix k-space -> images -> noise pre-whitening -> coil combination
%   -> B0 map from 1H (2-echo phase difference or 3+-echo water/fat Dixon)
%   -> species fit (bSSFP signal model, known B0)  [or GRE model / toolbox]
%   -> overlay on 1H DICOM
%
% Works for 2D and 3D (Par dimension). Geometry (field map -> DMI grid,
% DMI -> 1H DICOM) is done in patient coordinates from twix / DICOM headers.
%
% Needs on path: mapVBVD, bssfp_signal.m, ISMRM fat-water toolbox
%   (fw_i2cm0c_3pluspoint_tsaojiang: only for fmMethod 'dixon' and
%   fitMethod 'toolbox'), optionally psd_denoise / fft2c / ifft2c
%
% Jie Xiang, Yale MRRC
% 11/2026: pre-whitening, Walsh coil combination, bSSFP model fit with
%          profile / steady-state correction, 3-echo Dixon field map,
%          footprint-averaged field map (mean + intravoxel spread)

clear; close all; clc

% ===================== 0. CONFIG =====================
foldername = 'F:\CVData\DMI\Exams\20240731_DP_NatAbund\raw\';
cfg.dmiFile  = [foldername,'meas_MID00084_FID15810_MESSFP_SA80_RA0_Ave500.dat'];
cfg.fmFile   = [foldername,'meas_MID00079_FID15805_ME2GRE_dTE2_5_map500.dat'];
cfg.anatFile = [foldername,'24183518_1Hdicom'];
cfg.outFile  = [foldername,'DMI_result.mat'];

% --- k-space / recon ---
cfg.rep        = 1;            % repetition to reconstruct
cfg.sumPhs     = true;         % sum cardiac phases (Phs dim)
cfg.fermi      = [0.45 20];    % [cutoff steepness], [] = off
cfg.zf         = [2 2 1];      % zero-fill factors [readout phase partition]
cfg.removeOS   = true;         % crop 2x readout oversampling
cfg.prewhiten  = true;         % noise pre-whitening (noise scan in .dat, else image background)
cfg.coilComb   = 'walsh';      % 'walsh'  : whitened, TE-independent complex weights from all echoes
                               % 'toolbox': pass all coils to the toolbox (old behaviour, RSS magnitude)
cfg.sensSmooth = 5;            % neighbourhood (pixels) for the coil-correlation matrix
cfg.usePSD     = false;        % your psd_denoise (needs fft2c/ifft2c)

% --- field map (1H) ---
cfg.useFieldmap = true;
cfg.fmMethod    = 'auto';      % 'phasediff' (echo 1,2) | 'dixon' (>=3 echoes, water/fat) | 'auto'
cfg.fmEchoes    = [];          % [] = all echoes
cfg.fmSmooth    = 0;           % complex smoothing of 1H phase difference (pixels), 0 = off
cfg.fmMaskFrac  = 0.02;        % 1H pixels with |img| < frac * 99th percentile are not used;
cfg.fmCoherence = 0.8;         % ... nor pixels whose phase is incoherent with their 3x3 neighbours (noise)
                               % measured pixels are never modified, only gaps are filled

% --- species fit ---
cfg.fitMethod  = 'bssfp';      % 'bssfp' : bSSFP model, known B0, profile + steady-state corrected
                               % 'gre'   : exp(i*2*pi*f*TE) model, known B0 (no amplitude model)
                               % 'toolbox': hierarchical IDEAL (estimates B0 again)
cfg.ppmCarrier = 4.8;          % carrier on water
%                 name           ppm   T1[s]  T2[s]   (2H approx., De Feyter 2018 - verify)
cfg.species    = {'water',       4.8,  0.320, 0.032;
                  'fat/lactate', 1.3,  0.297, 0.061;
                  'glucose',     3.8,  0.064, 0.032};
cfg.TR         = [];           % [s]   [] = from twix header (check the printout!)
cfg.flip       = 60;           % [deg] own coil + own calibration: protocol value (90) is not the real flip; [] = from twix header
cfg.intravoxel = 'fieldmap';   % intravoxel B0 SD: 'fieldmap' (from 1H map) or a number in Hz
cfg.b0Refine   = [];           % e.g. [-5 0.5 5]: residual 2H B0 search [Hz] (start step stop); [] = trust 1H map
cfg.minProfile = 0.3;          % report voxels where a species sits near a bSSFP stop band
cfg.T2starCorr = 0;            % toolbox only

% --- geometry / overlay ---
cfg.signs      = [1 1 1];      % array index direction vs physical [R P S]; calibrate once
cfg.calibSigns = false;        % true = show 4 in-plane sign options and stop
cfg.ovScale    = 0.8;          % color max = ovScale * max over all maps
cfg.ovThresh   = 0; %0.15;     % transparent below this fraction

gyro1H = 42.577478518;  gyro2H = 6.535902854;   % MHz/T

% ===================== 1. DMI: k-space -> images =====================
[kD, twD, noiseD, ~, kvarD] = readKspace(cfg.dmiFile, cfg.sumPhs, cfg.rep);   % [Col Lin Par Cha Eco]
[kD, voxD0]  = prepKspace(kD, twD, false);
[imgD, voxD] = kspace2img(kD, voxD0, cfg);                          % [Nr Np Nz Nc Ne]
geoD = twixGeom(twD, 1);
[Nr, Np, Nz, Nc, Ne] = size(imgD);
myD = twD.hdr.MeasYaps;
TE  = cell2mat(myD.alTE(1:Ne)) * 1e-6;                              % s
f0D = myD.sTXSPEC.asNucleusInfo{1}.lFrequency;                      % Hz
TRh = hdrNum(myD, 'alTR') * 1e-6;  flipH = hdrNum(myD, 'adFlipAngleDegree');
% our ME-bSSFP stores alTR = (bSSFP TR) x (# partitions); the echoes sit
% (nearly) symmetric around TR/2, so TE(1)+TE(end) is a second estimate
TRpar = TRh / max(1, getf(myD.sKSpace, 'lPartitions'));
TRsym = TE(1) + TE(end);
if isempty(cfg.TR)
    if TRh > 2*TE(end), cfg.TR = TRpar; else, cfg.TR = TRh; end
    % echoes must lie inside one TR; segmented 2D: alTR = TR x segments, not partitions
    if cfg.TR <= TE(end), cfg.TR = TRsym; fprintf('WARNING: TR <= last TE, using TE1+TEend\n'); end
end
if isempty(cfg.flip), cfg.flip = flipH; end
zfD = cfg.zf; if Nz == 1, zfD(3) = 1; end
fprintf('DMI: %d x %d x %d, %d coils, %d echoes, f0 = %d Hz\n', Nr, Np, Nz, Nc, Ne, f0D);
fprintf('     voxel (zero-filled grid) = %.1f x %.1f x %.1f mm\n', voxD);
fprintf('     TE = %s ms\n', mat2str(round(TE*1e5)/100));
fprintf('     TR used = %.2f ms  (alTR %.2f, alTR/partitions %.2f, TE1+TEend %.2f)  <- CHECK\n', ...
        cfg.TR*1e3, TRh*1e3, TRpar*1e3, TRsym*1e3);
fprintf('     flip = %g deg (header %g)\n', cfg.flip, flipH);

% ===================== 2. pre-whitening + coil combination =====================
% (a) noise covariance Psi (Nc x Nc).  (b) W = inv(chol(Psi,'lower')) makes the
% coil noise white: W*Psi*W' = I.  Whitening is linear and identical for all
% echoes, so it does not touch the TE-dependent phase.
if cfg.prewhiten
    [Psi, psiSrc] = noiseCovariance(noiseD, imgD);
    W = inv(chol(Psi, 'lower'));
    imgD = coilMatrix(imgD, W);
    if strcmp(psiSrc, 'noise scan')
        % Psi was measured per k-space sample -> image-domain noise SD after
        % filter / zero-fill / FFT scaling, so the images end up in SNR units
        % (includes the per-line averaging done by mapVBVD)
        imgD = imgD / imgNoiseStd(kvarD, size(kD,1), twD, voxD0, cfg);
    end
    d = sqrt(diag(Psi)); C = abs(Psi) ./ (d*d.');
    fprintf('Pre-whitening: Psi from %s. coil noise SD (rel.) = %s\n', psiSrc, mat2str(round(d.'/max(d)*100)/100));
    fprintf('               |noise correlation| =\n'); disp(round(C*100)/100);
end

switch cfg.coilComb
    case 'walsh',   [imgC, wC] = walshCombine(imgD, cfg.sensSmooth);  % [Nr Np Nz 1 Ne]
    case 'toolbox', imgC = imgD;                                      % combined inside IDEAL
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
for e = 1:Ne, nexttile(e);    imagesc(abs(sum(imgC(:,:,zc,:,e),4)));   axis image off; colorbar; title(sprintf('TE %.2f ms',TE(e)*1e3)); end
for e = 1:Ne, nexttile(Ne+e); imagesc(angle(sum(imgC(:,:,zc,:,e),4))); axis image off; end

% ===================== 3. B0 map (1H) -> 2H Hz on DMI grid =====================
fmapD = zeros(Nr, Np, Nz);     % voxel-mean 2H off-resonance [Hz]
fsigD = zeros(Nr, Np, Nz);     % intravoxel SD [Hz]
if cfg.useFieldmap
    [kF, twF, noiseF, msF] = readKspace(cfg.fmFile, true, 1);
    [kF, voxF] = prepKspace(kF, twF, msF);
    cfgF = cfg; cfgF.fermi = []; cfgF.zf = [1 1 1]; cfgF.multiSlice = msF;
    [imgF, voxF] = kspace2img(kF, voxF, cfgF);
    myF  = twF.hdr.MeasYaps;
    TEF  = cell2mat(myF.alTE(1:size(imgF,5))) * 1e-6;
    f0F  = myF.sTXSPEC.asNucleusInfo{1}.lFrequency;
    if cfg.prewhiten && size(imgF,4) > 1
        imgF = coilMatrix(imgF, inv(chol(noiseCovariance(noiseF, imgF), 'lower')));
    end

    [f1H, magF, validF, fmUsed] = fieldmap1H(imgF, TEF, f0F, cfg);

    % to 2H, relative to the DMI carrier
    f2H = f1H*gyro2H/gyro1H + (f0F*gyro2H/gyro1H - f0D);

    PF = fmPixelCoords(twF, size(f1H), voxF, msF, cfg.signs);
    [fmapD, fsigD, fracMeas] = fieldmapToDMI(f2H, magF, validF, PF, geoD, voxD, [Nr Np Nz], zfD, cfg.signs);
    fprintf('Field map (%s): %.0f%% of DMI voxels contain measured 1H pixels, rest filled from neighbours\n', fmUsed, 100*fracMeas);

    figure('Name','B0'); tiledlayout(1,3,'TileSpacing','compact');
    zF = ceil(size(f1H,3)/2);
    nexttile; imagesc(f1H(:,:,zF).*validF(:,:,zF)); axis image off; colorbar; title(['B0 1H [Hz] (',fmUsed,')']);
    nexttile; imagesc(fmapD(:,:,zc)); axis image off; colorbar; title('2H voxel mean [Hz]');
    nexttile; imagesc(fsigD(:,:,zc)); axis image off; colorbar; title('2H intravoxel SD [Hz]');

    imgC = imgC .* exp(-1i*2*pi*fmapD .* reshape(TE,1,1,1,1,[]));   % demodulate B0
end
% voxels with mean echo SNR > 5 (for statistics, and saved for MESSFP_SIMU:
% measured 2H voxel-mean B0 and intravoxel SD in the voxels that matter)
sigvox = sqrt(sum(abs(sum(imgC,4)).^2, 5) / Ne) > 5;
b0dist = struct('b0', fmapD(sigvox), 'sigma', fsigD(sigvox), 'TR', cfg.TR, 'f0', f0D, ...
                'ppmCarrier', cfg.ppmCarrier, 'file', cfg.dmiFile);

% ===================== 4. geometry sign calibration (once, phantom) =====================
if cfg.calibSigns
    ref = {sqrt(sum(abs(sum(imgC(:,:,:,:,1),4)).^2, 4))};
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

% ===================== 5. species fit =====================
nS = size(cfg.species,1);
sp = struct('name', cfg.species(:,1), 'ppm', cfg.species(:,2), 'T1', cfg.species(:,3), 'T2', cfg.species(:,4));
if ischar(cfg.intravoxel), sigV = fsigD; else, sigV = cfg.intravoxel * ones(Nr,Np,Nz); end

switch cfg.fitMethod
    case {'bssfp', 'gre'}
        if size(imgC,4) > 1, error('fitMethod %s needs coil-combined data (coilComb = ''walsh'')', cfg.fitMethod); end
        fit = fitSpecies(imgC, TE, fmapD, sigV, sp, f0D, cfg);
        outParams.species  = struct('name', {sp.name}, 'amps', fit.amps);
        outParams.fiterror = fit.res;
        outParams.fmap     = fit.fmap;
        outParams.profile  = fit.profile;
        fprintf(['Fit (%s): noise check median sqrt(residual/(Ne-nS)) = %.2f\n', ...
                 '          (1 = pure noise in SNR units; >1 = extra noise (ghosts, noise-scan BW) or model misfit)\n'], ...
                cfg.fitMethod, fit.noiseCheck);
        if strcmp(cfg.fitMethod, 'bssfp')
            fprintf('   (%d voxels with mean echo SNR > 5)\n', nnz(sigvox));
            for s = 1:nS
                fprintf('   %-12s profile < %.2f in %4.1f%% of them\n', sp(s).name, cfg.minProfile, ...
                        100*mean(fit.profile{s}(sigvox) < cfg.minProfile));
            end
        end

    case 'toolbox'
        data.images = single(imgC);                     % [Nr Np Nz Ncoil Ne]
        data.TE = TE(:).';
        data.FieldStrength = f0D/1e6/42.576;            % toolbox uses 42.576 MHz/T internally
        data.PrecessionIsClockwise = 1;
        algo = struct;
        for s = 1:nS
            algo.species(s).name      = sp(s).name;
            algo.species(s).frequency = sp(s).ppm - cfg.ppmCarrier;
            algo.species(s).relAmps   = 1;
        end
        algo.AssumeSinglePeakAsWater = 0;
        algo.MinFractSizeToDivide    = 0.01;
        algo.MaxNumDiv               = 7;
        algo.CorrectAmpForT2star     = cfg.T2starCorr;
        outParams = fw_i2cm0c_3pluspoint_tsaojiang(data, algo);
end
maps = arrayfun(@(s) abs(double(outParams.species(s).amps)), 1:nS, 'uni', 0);

figure('Name',['species fit: ',cfg.fitMethod]); tiledlayout(1,nS+1,'TileSpacing','compact');
for s = 1:nS, nexttile; imagesc(maps{s}(:,:,zc)); axis image off; colorbar; title(sp(s).name); end
nexttile; imagesc(abs(outParams.fiterror(:,:,zc))); axis image off; colorbar; title('fit residual');
if strcmp(cfg.fitMethod, 'bssfp')
    figure('Name','bSSFP profile weight'); tiledlayout(1,nS,'TileSpacing','compact');
    for s = 1:nS, nexttile; imagesc(fit.profile{s}(:,:,zc), [0 1]); axis image off; colorbar; title([sp(s).name,' profile']); end
end

% ===================== 6. overlay on 1H =====================
[maps1H, A] = overlayOn1H(maps, cfg.anatFile, geoD, voxD, cfg);

save(cfg.outFile, 'cfg', 'outParams', 'maps', 'maps1H', 'A', 'geoD', 'voxD', 'TE', 'fmapD', 'fsigD', 'b0dist');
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

function [k, tw, noise, multiSlice, kvar] = readKspace(file, sumPhs, rep)
% -> k [Col Lin Par Cha Eco] (multi-slice 2D: slices in dim 3), averages averaged
%    noise [Nsamples x Cha] from a noise-adjust scan if the .dat contains one
%    kvar  [1 Lin Par] relative noise variance of every k-space line after
%          mapVBVD averaging (divides by the # of averages of that line) and
%          summing segments / cardiac phases:  sum over Seg,Phs of 1/count
tw = mapVBVD(file);
noise = [];
if ~iscell(tw), tw = {tw}; end
for i = 1:numel(tw)
    if isfield(tw{i}, 'noise')
        tw{i}.noise.flagRemoveOS = false;
        n  = tw{i}.noise(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:,:);   % Col Cha ...
        nc = size(n, 2);
        noise = reshape(permute(n, [2 1 3:ndims(n)]), nc, []).';
    end
end
tw = tw{end};
tw.image.flagRemoveOS  = false;
tw.image.flagDoAverage = true;                 % average Ave dim while reading
k = tw.image(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:,:); % Col Cha Lin Par Sli Ave Phs Eco Rep Set Seg ...
k = sum(k, 11);                                % segments
if sumPhs, k = sum(k, 7); else, k = k(:,:,:,:,:,:,1,:,:,:,:); end
k = k(:,:,:,:,:,1,1,:,rep,1,1);
sz = size(k); sz(end+1:8) = 1;
k = reshape(k, sz([1 2 3 4 5 8]));             % Col Cha Lin Par Sli Eco
multiSlice = sz(5) > 1 && sz(4) == 1;
if multiSlice
    k = permute(k, [1 3 5 2 6 4]);             % Col Lin Sli Cha Eco
else
    k = permute(k(:,:,:,:,1,:), [1 3 4 2 6 5]); % Col Lin Par Cha Eco
end
% per-line noise variance (1 = one acquisition)
im  = tw.image;
L   = im.Lin(:) - im.skipLin;  Pq = im.Par(:) - im.skipPar;
sel = im.Eco(:) == 1 & im.Rep(:) == rep & im.Sli(:) == 1;
if ~sumPhs, sel = sel & im.Phs(:) == 1; end
[u, ~, ic] = unique([L(sel) Pq(sel) im.Seg(sel).' im.Phs(sel).'], 'rows');
cnt  = accumarray(ic, 1);
kvar = accumarray(u(:,1:2), 1./cnt, [max(size(k,2), max(u(:,1))) max(size(k,3), max(u(:,2)))]);
kvar = reshape(kvar(1:size(k,2), 1:size(k,3)), [1 size(k,2) size(k,3)]);
end

function [k, vox] = prepKspace(k, tw, multiSlice)
% place k-space center at N/2+1 of the full matrix; voxel size in mm
my = tw.hdr.MeasYaps; ks = my.sKSpace; sl = getSlice(my, 1);
Ncol = size(k,1);
Nlin = ks.lPhaseEncodingLines;
k = padCenter(k, 2, Nlin, tw.image.centerLin(1));
pOS = getf(ks, 'dPhaseOversamplingForDialog');
if multiSlice
    vox3 = sl.dThickness;
else
    Npar = 1;
    if size(k,3) > 1
        Npar = ks.lPartitions;
        k = padCenter(k, 3, Npar, tw.image.centerPar(1));
    end
    vox3 = sl.dThickness*(1+getf(ks, 'dSliceOversamplingForDialog'))/Npar;
end
vox = [2*sl.dReadoutFOV/Ncol, sl.dPhaseFOV*(1+pOS)/Nlin, vox3];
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
ms = isfield(cfg, 'multiSlice') && cfg.multiSlice;   % dim 3 = slices, no FFT
[Nx, Ny, Nz, ~, ~] = size(k);
use3 = Nz > 1 && ~ms;
if ~isempty(cfg.fermi)
    [a, b, c] = ndgrid(1:Nx, 1:Ny, 1:Nz);
    r = sqrt((abs(a-Nx/2)/Nx).^2 + (abs(b-Ny/2)/Ny).^2 + use3*(abs(c-Nz/2)/Nz).^2);
    k = k .* (1 ./ (1 + exp((r - cfg.fermi(1)) * cfg.fermi(2))));
end
zf = cfg.zf; if ~use3, zf(3) = 1; end
N0 = [Nx Ny Nz];
for d = 1:3
    if zf(d) > 1, k = padCenter(k, d, N0(d)*zf(d), floor(N0(d)/2)+1); end
end
vox = vox ./ zf;
img = k;
for d = 1:(2 + use3)
    if size(img, d) > 1
        img = fftshift(fft(ifftshift(img, d), [], d), d);   % forward FFT = your fft2c convention
    end
end
img = img / sqrt(size(img,1)*size(img,2)*(use3*size(img,3) + ~use3));
if cfg.removeOS
    n = size(img,1); img = img(round(n/4)+1:round(3*n/4), :, :, :, :);   % voxel size unchanged
end
end

% ---------------- noise / coils ----------------
function [Psi, src] = noiseCovariance(noise, img)
% Psi = E[n n^H] (Nc x Nc)
if ~isempty(noise) && size(noise,2) == size(img,4)
    src = 'noise scan';
    X = noise;
else
    % fallback: voxels with the lowest energy over all coils/echoes = background
    src = 'image background';
    [Nr, Np, Nz, Nc, Ne] = size(img);
    e = sum(sum(abs(img).^2, 4), 5);
    t = sort(e(:)); sel = e(:) <= t(max(1, round(0.15*numel(t))));
    X = reshape(permute(img, [1 2 3 5 4]), Nr*Np*Nz, Ne, Nc);
    X = reshape(X(sel, :, :), [], Nc);
end
X = X - mean(X, 1);
Psi = (X' * X) / size(X, 1);
Psi = (Psi + Psi') / 2;
end

function img = coilMatrix(img, M)
% img(:,:,:,c,:) -> sum_c' M(c,c') img(:,:,:,c',:)
sz = size(img); sz(end+1:5) = 1;
x = reshape(permute(img, [4 1 2 3 5]), sz(4), []);
img = permute(reshape(M * x, [size(M,1) sz([1 2 3 5])]), [2 3 4 1 5]);
end

function s = imgNoiseStd(kvar, Ncol, tw, vox, cfg)
% image-domain noise SD when each acquired k-space sample has variance kvar
% (relative to one acquisition), pushed through the same placement, filter,
% zero-fill and FFT scaling as the data
sd = repmat(sqrt(kvar), [Ncol 1 1]);                        % [Col Lin Par]
sd = prepKspace(sd, tw, false);
n  = sd .* (randn(size(sd)) + 1i*randn(size(sd))) / sqrt(2);
im = kspace2img(n, vox, cfg);
s  = sqrt(mean(abs(im(:)).^2));
end

function [c, w] = walshCombine(img, n)
% TE-independent complex coil weights (Walsh / adaptive combine using all echoes)
%   R(voxel) = sum over neighbourhood and echoes of s s^H   (Nc x Nc)
%   w        = principal eigenvector of R   (proportional to coil sensitivities)
%   c(TE)    = w^H s(TE)   -> linear, same weights for every echo, |w| = 1
% With pre-whitened data this is the SNR-optimal (Roemer) combination and the
% combined noise stays complex Gaussian with the same variance (no RSS bias).
[Nr, Np, Nz, Nc, Ne] = size(img);
if Nc == 1, c = img; w = ones(Nr,Np,Nz); return; end
R = zeros(Nr, Np, Nz, Nc, Nc);
for a = 1:Nc
    for b = a:Nc
        r = sum(img(:,:,:,a,:) .* conj(img(:,:,:,b,:)), 5);
        if n > 0, r = boxSmooth(r, n); end
        R(:,:,:,a,b) = r; R(:,:,:,b,a) = conj(r);
    end
end
R = reshape(R, [], Nc, Nc);
pw = squeeze(sum(sum(sum(sum(abs(img).^2, 1), 2), 3), 5));
[~, iref] = max(pw);                        % phase reference coil (keeps phase smooth)
w = zeros(size(R,1), Nc);
for v = 1:size(R,1)
    [V, D] = eig(reshape(R(v,:,:), Nc, Nc));
    [~, im] = max(real(diag(D)));
    u = V(:, im);
    w(v,:) = u * exp(-1i*angle(u(iref)));
end
w = reshape(w, [Nr Np Nz Nc]);
c = sum(conj(w) .* img, 4);
end

function x = boxSmooth(x, n)
ker = ones(n, n, min(n, size(x,3))); ker = ker / sum(ker(:));
x = convn(x, ker, 'same');
end

% ---------------- field map ----------------
function [f, mag, valid, method] = fieldmap1H(img, TE, f0, cfg)
% 1H off-resonance [Hz] on the field-map grid (data phase convention)
ech = cfg.fmEchoes; if isempty(ech), ech = 1:size(img,5); end
method = cfg.fmMethod;
if strcmp(method, 'auto')
    if numel(ech) >= 3, method = 'dixon'; else, method = 'phasediff'; end
end
switch method
    case 'phasediff'
        e1 = ech(1); e2 = ech(2);
        % sum_c conj(s1) s2: coil phase cancels, coils weighted by |S_c|^2
        z12 = sum(conj(img(:,:,:,:,e1)) .* img(:,:,:,:,e2), 4);
        if cfg.fmSmooth > 0, z12 = boxSmooth(z12, cfg.fmSmooth); end
        f   = angle(z12) / (2*pi*(TE(e2)-TE(e1)));
        mag = sqrt(sum(abs(img(:,:,:,:,e1)).^2, 4));
    case 'dixon'
        c = walshCombine(img(:,:,:,:,ech), 3);
        [f, mag] = dixonFieldmap(c, TE(ech), f0, cfg);
end
% reliability mask (only decides which pixels are USED; values are untouched):
%  - magnitude above fmMaskFrac x 99th percentile
%  - local phase coherence |sum_3x3 z12| / sum_3x3 |z12| > fmCoherence
%    (noise: random phase -> ~0.3; tissue with smooth B0 -> ~1)
z = sum(conj(img(:,:,:,:,ech(1))) .* img(:,:,:,:,ech(2)), 4);
coh = abs(convn(z, ones(3), 'same')) ./ (convn(abs(z), ones(3), 'same') + eps);
t = sort(mag(:)); ref = t(max(1, round(0.99*numel(t))));
valid = mag > cfg.fmMaskFrac * ref & coh > cfg.fmCoherence;
end

function [f, mag] = dixonFieldmap(c, TE, f0, cfg)
% water/fat (6-peak fat) field map from >=3 echoes.
% 1) toolbox hierarchical IDEAL solves the water/fat ambiguity (initial map)
% 2) its outParams.phasemap is the CORRECTION it applied: img.*phasemap^(TE/dTE)
%    -> phasemap = exp(-i*2*pi*f*dTE), i.e. f = -angle(phasemap)/(2*pi*dTE)
%    (verified on synthetic data; note the minus sign). A global offset search
%    over one ambiguity period is kept as a safeguard (finds ~0 normally).
% 3) small per-voxel refinement of f (variable projection, residual smoothed 3x3)
TE = TE(:).'; Ne = numel(TE);
fatppm = [-3.80 -3.40 -2.60 -1.94 -0.39 0.60]; fatamp = [0.087 0.693 0.128 0.004 0.039 0.048];
d.images = c; d.TE = TE; d.FieldStrength = f0/1e6/42.576; d.PrecessionIsClockwise = 1;
a.Verbose = 0;
a.species(1).name = 'water'; a.species(1).frequency = 0;      a.species(1).relAmps = 1;
a.species(2).name = 'fat';   a.species(2).frequency = fatppm; a.species(2).relAmps = fatamp;
% (without species the toolbox opens an input GUI and waits)
o = fw_i2cm0c_3pluspoint_tsaojiang(d, a);
dTE = median(diff(sort(TE)));
finit = -angle(o.phasemap) / (2*pi*dTE);

A = [ones(Ne,1), exp(1i*2*pi*TE(:)*(fatppm*f0/1e6)) * fatamp(:)];
P = eye(Ne) - A*pinv(A);                                   % residual projector
S = reshape(c, [], Ne);
mag = sqrt(sum(abs(S).^2, 2));
t = sort(mag); m = mag > 0.05*t(max(1, round(0.99*numel(t))));
res = @(Ss, ff) sum(abs((Ss .* exp(-1i*2*pi*ff(:)*TE)) * P.').^2, 2);

offs = (-0.5:1/180:0.5-1/180) / dTE;                       % global offset search
cost = arrayfun(@(o) sum(res(S(m,:), finit(m) + o)), offs);
[~, ib] = min(cost);
f = finit(:) + offs(ib);
fprintf('Dixon field map: toolbox phasemap offset = %.1f Hz (calibrated)\n', offs(ib));

loc = linspace(-0.05, 0.05, 21) / dTE;                     % local refinement
sz = size(o.phasemap); sz(end+1:3) = 1;
C = zeros(numel(f), numel(loc));
for q = 1:numel(loc)
    C(:,q) = reshape(convn(reshape(res(S, f + loc(q)), sz), ones(3,3)/9, 'same'), [], 1);   % in-plane
end
[~, iq] = min(C, [], 2);
f = reshape(f + loc(iq).', sz);
mag = reshape(abs(o.species(1).amps) + abs(o.species(2).amps), sz);
end

function P = fmPixelCoords(tw, sz, vox, multiSlice, s)
% patient coordinates [mm] of every field-map pixel (3 x N, order of f(:))
sz(end+1:3) = 1;
if multiSlice
    P = zeros(3, prod(sz));
    [I, J] = ndgrid(1:sz(1), 1:sz(2));
    np = sz(1)*sz(2);
    for z = 1:sz(3)
        g = twixGeom(tw, z);
        P(:, (z-1)*np + (1:np)) = idx2pat(g, vox, [sz(1) sz(2) 1], s, I, J, ones(size(I)));
    end
else
    [I, J, K] = ndgrid(1:sz(1), 1:sz(2), 1:sz(3));
    P = idx2pat(twixGeom(tw, 1), vox, sz, s, I, J, K);
end
end

function [fm, fs, fracMeas] = fieldmapToDMI(f, mag, valid, P, geoD, voxD, szD, zf, s)
% Every valid 1H pixel is assigned to the DMI grid voxel it lies in. Over the
% nominal DMI voxel footprint (zf grid voxels per dim) we take the
% magnitude-weighted mean (-> voxel B0) and SD (-> intravoxel spread).
% Measured values are not smoothed or zeroed; DMI voxels without any valid
% 1H pixel are filled from neighbouring voxels only.
szD(end+1:3) = 1;
[I, J, K] = pat2idx(geoD, voxD, szD, s, P);
i = round(I(:)); j = round(J(:)); k = round(K(:));
in = valid(:) & i>=1 & i<=szD(1) & j>=1 & j<=szD(2) & k>=1 & k<=szD(3);
w  = mag(:); w = w(in); ff = f(:); ff = ff(in);
idx = sub2ind(szD, i(in), j(in), k(in));
Sw   = reshape(accumarray(idx, w,        [prod(szD) 1]), szD);
Swf  = reshape(accumarray(idx, w.*ff,    [prod(szD) 1]), szD);
Swff = reshape(accumarray(idx, w.*ff.^2, [prod(szD) 1]), szD);
ker = footprintKernel(zf);
Sw = convn(Sw, ker, 'same'); Swf = convn(Swf, ker, 'same'); Swff = convn(Swff, ker, 'same');
have = Sw > 0;
fm = zeros(szD); fs = zeros(szD);
fm(have) = Swf(have) ./ Sw(have);
fs(have) = sqrt(max(Swff(have) ./ Sw(have) - fm(have).^2, 0));
fracMeas = mean(have(:));
[fm, fs] = fillFromNeighbours(fm, fs, have);
end

function ker = footprintKernel(zf)
% box of width zf grid voxels centred on the voxel (even zf: half weights at both ends)
k1 = cell(1,3);
for d = 1:3
    if mod(zf(d),2) == 1, k1{d} = ones(zf(d),1); else, k1{d} = [0.5; ones(zf(d)-1,1); 0.5]; end
end
ker = k1{1} .* reshape(k1{2},1,[]) .* reshape(k1{3},1,1,[]);
end

function [m, s] = fillFromNeighbours(m, s, have)
ker = ones(3, 3, min(3, size(m,3)));
for it = 1:500
    if all(have(:)), break; end
    cnt = convn(double(have), ker, 'same');
    if ~any(cnt(:) > 0), break; end
    sm = convn(m.*have, ker, 'same'); ss = convn(s.*have, ker, 'same');
    new = ~have & cnt > 0;
    m(new) = sm(new) ./ cnt(new); s(new) = ss(new) ./ cnt(new);
    have = have | new;
end
end

% ---------------- species fit ----------------
function fit = fitSpecies(img, TE, fmap, fsig, sp, f0, cfg)
% Linear least squares per voxel with known B0:  s = A * rho
%   img   : [Nr Np Nz 1 Ne], already demodulated by exp(-i*2*pi*fmap*TE)
%   'bssfp': A(n,j) = bssfp_signal(TE_n, df_j + fmap) * exp(-i*2*pi*fmap*TE_n)
%            -> rho_j is in units of M0 (steady state, profile and T2 decay
%               are inside the basis, so they are corrected)
%   'gre'  : A(n,j) = exp(i*2*pi*df_j*TE_n)  (rho = signal amplitude)
% Optional cfg.b0Refine: residual B0 grid search on the 2H data, residual
% smoothed in-plane (3x3) before picking the minimum.
[Nr, Np, Nz, ~, Ne] = size(img); Nv = Nr*Np*Nz; nS = numel(sp);
S   = reshape(img, Nv, Ne);
fB  = fmap(:); sg = fsig(:); TE = TE(:).';
dfs = ([sp.ppm] - cfg.ppmCarrier) * f0/1e6;                % Hz
grid = 0;
if ~isempty(cfg.b0Refine), grid = cfg.b0Refine(1):cfg.b0Refine(2):cfg.b0Refine(3); end

if numel(grid) > 1
    cost = zeros(Nv, numel(grid));
    for g = 1:numel(grid)
        [~, r] = lsBatch(speciesBasis(grid(g), TE, dfs, fB, sg, sp, cfg), S);
        cost(:,g) = reshape(convn(reshape(r, Nr, Np, Nz), ones(3,3,1), 'same'), [], 1);
    end
    [~, ig] = min(cost, [], 2);
    delta = reshape(grid(ig), [], 1);
else
    delta = zeros(Nv, 1);
end
A = speciesBasis(delta, TE, dfs, fB, sg, sp, cfg);
[rho, r] = lsBatch(A, S);

fit.amps = cell(1, nS); fit.profile = cell(1, nS);
for j = 1:nS
    fit.amps{j} = reshape(rho(:,j), Nr, Np, Nz);
    if strcmp(cfg.fitMethod, 'bssfp')
        % |signal at TE closest to TR/2| relative to the best off-resonance
        % without intravoxel spread -> combines bSSFP profile position AND
        % intravoxel dephasing; small = little signal per M0 = noisy correction
        [~, im] = min(abs(TE - cfg.TR/2));
        p = struct('TR', cfg.TR, 'alpha', cfg.flip, 'T1', sp(j).T1, 'T2', sp(j).T2, 'sigma', 0);
        pmax = max(abs(bssfp_signal(TE(im), linspace(-0.5, 0.5, 721).'/cfg.TR, p)));
        fit.profile{j} = reshape(abs(A(:,im,j)) / pmax, Nr, Np, Nz);
    else
        fit.profile{j} = ones(Nr, Np, Nz);
    end
end
fit.res  = reshape(sqrt(max(r, 0)), Nr, Np, Nz);
fit.fmap = fmap + reshape(delta, Nr, Np, Nz);
fit.noiseCheck = median(sqrt(max(r, 0) / max(Ne - nS, 1)));
end

function A = speciesBasis(delta, TE, dfs, fB, sg, sp, cfg)
% A [Nv Ne nS]: signal of each species per unit amplitude, in the frame of the
% demodulated data (the data were multiplied by exp(-i*2*pi*fB*TE))
Nv = numel(fB); nS = numel(sp);
A = zeros(Nv, numel(TE), nS);
for j = 1:nS
    if strcmp(cfg.fitMethod, 'bssfp')
        p = struct('TR', cfg.TR, 'alpha', cfg.flip, 'T1', sp(j).T1, 'T2', sp(j).T2, 'sigma', sg);
        A(:,:,j) = bssfp_signal(TE, dfs(j) + fB + delta, p) .* exp(-1i*2*pi*fB*TE);
    else
        A(:,:,j) = exp(1i*2*pi*(dfs(j) + delta)*TE) .* ones(Nv,1);
    end
end
end

function [rho, r] = lsBatch(A, S)
% per-voxel least squares, vectorised over voxels
%   A [Nv Ne nS], S [Nv Ne] -> rho [Nv nS], r = ||s - A rho||^2
[Nv, ~, nS] = size(A);
G = zeros(Nv, nS, nS); b = zeros(Nv, nS);
for i = 1:nS
    b(:,i) = sum(conj(A(:,:,i)) .* S, 2);
    for j = i:nS
        G(:,i,j) = sum(conj(A(:,:,i)) .* A(:,:,j), 2);
        G(:,j,i) = conj(G(:,i,j));
    end
end
tr = real(sum(G(:, 1:nS+1:end), 2));
for i = 1:nS, G(:,i,i) = G(:,i,i) + 1e-9*tr + eps; end
rho = solveBatch(G, b);
r = sum(abs(S).^2, 2) - real(sum(conj(b) .* rho, 2));
end

function x = solveBatch(G, b)
% Gaussian elimination (no pivoting; G Hermitian positive definite) per voxel
n = size(G, 2);
for kk = 1:n
    piv = G(:,kk,kk);
    for i = kk+1:n
        f = G(:,i,kk) ./ piv;
        G(:,i,kk:n) = G(:,i,kk:n) - f .* G(:,kk,kk:n);
        b(:,i) = b(:,i) - f .* b(:,kk);
    end
end
x = zeros(size(b));
for i = n:-1:1
    acc = b(:,i);
    for j = i+1:n, acc = acc - G(:,i,j) .* x(:,j); end
    x(:,i) = acc ./ G(:,i,i);
end
end

% ---------------- header / geometry ----------------
function v = hdrNum(my, f)
v = [];
if isfield(my, f), v = my.(f); if iscell(v), v = v{1}; end, end
end

function sl = getSlice(my, s)
sl = my.sSliceArray.asSlice; if iscell(sl), sl = sl{s}; else, sl = sl(s); end
end

function v = getf(s, f, g)
v = 0;
if nargin == 2
    if isfield(s, f), v = s.(f); end
elseif isfield(s, f) && isfield(s.(f), g)
    v = s.(f).(g);
end
end

function geo = twixGeom(tw, s)
sl = getSlice(tw.hdr.MeasYaps, s);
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
