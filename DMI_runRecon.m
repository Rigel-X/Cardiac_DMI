function res = DMI_runRecon(cfg, logFcn, progressFcn)
% res = DMI_runRecon(cfg, logFcn, progressFcn)
% Function version of DMI_pipeline.m (same processing), used by DMI_GUI.
%
%   cfg = DMI_runRecon('defaults')   -> default configuration
%   res = DMI_runRecon(cfg)          -> run; no figures are made
%
%   cfg.dmiFile   DMI twix .dat (required)
%   cfg.fmFile    1H multi-echo GRE twix .dat for the B0 map ('' = none)
%   cfg.anatFile  1H DICOM: char (one file) or cell of files (one series) ('' = none)
%   cfg.outFile   .mat to save ('' = do not save)
%   logFcn(str)          optional, receives every log line
%   progressFcn(f, msg)  optional, f in [0 1]
%
% res: images, field maps, species maps and the 1H overlay, see the end of
% this function. Display with DMI_viewer(res).
%
% Jie Xiang, Yale MRRC

if ischar(cfg) && strcmpi(cfg, 'defaults'), res = defaultCfg(); return; end
if nargin < 2 || isempty(logFcn),      logFcn = []; end
if nargin < 3 || isempty(progressFcn), progressFcn = @(f, m) []; end
cfg = fillDefaults(cfg);
say = @(varargin) logLine(logFcn, varargin{:});

gyro1H = 42.577478518;  gyro2H = 6.535902854;   % MHz/T
if isempty(cfg.dmiFile) || ~isfile(cfg.dmiFile), error('DMI raw data file not found: %s', cfg.dmiFile); end
useFM   = ~isempty(cfg.fmFile);
anatFiles = cfg.anatFile; if ischar(anatFiles), anatFiles = {anatFiles}; end
anatFiles = anatFiles(~cellfun(@isempty, anatFiles));
useAnat = ~isempty(anatFiles);

% ===================== 1. DMI: k-space -> images (per cardiac phase) =====================
progressFcn(0.02, 'Reading DMI raw data ...');
say('--- DMI: %s', cfg.dmiFile);
[kAll, twD, noiseD, ~, kvarAll] = readKspace(cfg.dmiFile, cfg.sumPhs, cfg.rep);   % [Col Lin Par Cha Eco Phs]
nPh = size(kAll, 6);
geoD = twixGeom(twD, 1);
if any(geoD.table), say('     table position offset %s mm added to the slice position (DICOM patient coordinates)', mat2str(geoD.table.')); end
myD = twD.hdr.MeasYaps;
Ne  = size(kAll, 5);
TE  = cell2mat(myD.alTE(1:Ne)) * 1e-6;
f0D = myD.sTXSPEC.asNucleusInfo{1}.lFrequency;
scanD = DMI_scanInfo(twD);
say('     scan: %s', scanD.text);
TRh = hdrNum(myD, 'alTR') * 1e-6;  flipH = hdrNum(myD, 'adFlipAngleDegree');
TRpar = TRh / max(1, getf(myD.sKSpace, 'lPartitions'));
TRsym = TE(1) + TE(end);
if isempty(cfg.TR)
    if TRh > 2*TE(end), cfg.TR = TRpar; else, cfg.TR = TRh; end
    % all echoes must lie inside one bSSFP TR. Segmented 2D scans store
    % alTR = TR x segments (not partitions), so alTR/partitions can be too
    % short -> fall back to the symmetric-echo estimate TE1 + TEend
    if cfg.TR <= TE(end)
        say('WARNING: TR %.2f ms <= last TE %.2f ms, using TE1+TEend = %.2f ms instead', cfg.TR*1e3, TE(end)*1e3, TRsym*1e3);
        cfg.TR = TRsym;
    end
end
if isempty(cfg.flip), cfg.flip = flipH; end

progressFcn(0.15, 'Images, pre-whitening and coil combination ...');
imgCs = cell(1, nPh);
for p = 1:nPh
    [kD, voxD0]  = prepKspace(kAll(:,:,:,:,:,p), twD, false);
    [imgD, voxD] = kspace2img(kD, voxD0, cfg);                      % [Nr Np Nz Nc Ne]
    if cfg.prewhiten
        if p == 1
            [Psi, psiSrc] = noiseCovariance(noiseD, imgD);
            W = inv(chol(Psi, 'lower'));
            d = sqrt(diag(Psi));
            say('Pre-whitening: Psi from %s. coil noise SD (rel.) = %s', psiSrc, mat2str(round(d.'/max(d)*100)/100));
        end
        imgD = coilMatrix(imgD, W);
        if strcmp(psiSrc, 'noise scan')
            imgD = imgD / imgNoiseStd(kvarAll(:,:,:,p), size(kD,1), twD, voxD0, cfg);
        end
    end
    switch cfg.coilComb
        case 'walsh',   imgC = walshCombine(imgD, cfg.sensSmooth);
        case 'toolbox', imgC = imgD;
        otherwise, error('unknown coilComb %s', cfg.coilComb);
    end
    if cfg.usePSD && size(imgC,4) == 1
        for e = 1:Ne
            for z = 1:size(imgC,3)
                imgC(:,:,z,1,e) = fft2c(psd_denoise(ifft2c(imgC(:,:,z,1,e))));
            end
        end
    end
    imgCs{p} = imgC;
end
Nc = size(imgD, 4);
clear imgD kD kAll
[Nr, Np, Nz, ~, ~] = size(imgCs{1});
zfD = cfg.zf; if Nz == 1, zfD(3) = 1; end
say('DMI: %d x %d x %d, %d coils, %d echoes, f0 = %d Hz', Nr, Np, Nz, Nc, Ne, f0D);
if nPh > 1, say('     %d cardiac phases reconstructed separately', nPh);
elseif ~cfg.sumPhs, say('     (only 1 cardiac phase in the data)'); end
say('     voxel (zero-filled grid) = %.1f x %.1f x %.1f mm', voxD);
say('     TE = %s ms', mat2str(round(TE*1e5)/100));
say('     TR used = %.2f ms  (alTR %.2f, alTR/partitions %.2f, TE1+TEend %.2f)  <- CHECK', ...
    cfg.TR*1e3, TRh*1e3, TRpar*1e3, TRsym*1e3);
say('     flip = %g deg (header %g)', cfg.flip, flipH);
imgEcho = zeros(Nr, Np, Nz, Ne, nPh);
for p = 1:nPh, imgEcho(:,:,:,:,p) = reshape(sum(imgCs{p}, 4), Nr, Np, Nz, Ne); end   % before B0 demodulation

% ===================== 3. B0 map (1H) -> 2H Hz on DMI grid =====================
fmapD = zeros(Nr, Np, Nz);  fsigD = zeros(Nr, Np, Nz);
fm = struct('used', false);
if useFM
    progressFcn(0.4, 'Field map ...');
    if ~isfile(cfg.fmFile), error('Field map raw data not found: %s', cfg.fmFile); end
    say('--- Field map: %s', cfg.fmFile);
    [kF, twF, noiseF, msF] = readKspace(cfg.fmFile, true, 1);
    [kF, voxF] = prepKspace(kF, twF, msF);
    cfgF = cfg; cfgF.fermi = []; cfgF.zf = [1 1 1]; cfgF.multiSlice = msF;
    [imgF, voxF] = kspace2img(kF, voxF, cfgF);
    myF  = twF.hdr.MeasYaps;
    TEF  = cell2mat(myF.alTE(1:size(imgF,5))) * 1e-6;
    f0F  = myF.sTXSPEC.asNucleusInfo{1}.lFrequency;
    scanF = DMI_scanInfo(twF);
    say('     scan: %s', scanF.text);
    if cfg.prewhiten && size(imgF,4) > 1
        imgF = coilMatrix(imgF, inv(chol(noiseCovariance(noiseF, imgF), 'lower')));
    end
    [f1H, magF, validF, fmUsed, fmMsg] = fieldmap1H(imgF, TEF, f0F, cfg);
    if ~isempty(fmMsg), say('%s', fmMsg); end
    f2H = f1H*gyro2H/gyro1H + (f0F*gyro2H/gyro1H - f0D);
    say('Carrier offset: 1H f0 scaled to 2H minus DMI f0 = %.1f Hz (%.2f ppm)', f0F*gyro2H/gyro1H - f0D, (f0F*gyro2H/gyro1H - f0D)/f0D*1e6);
    PF = fmPixelCoords(twF, size(f1H), voxF, msF, cfg.signs);
    [fmapD, fsigD, fracMeas, fmSl] = fieldmapToDMI(f2H, magF, validF, PF, geoD, voxD, [Nr Np Nz], zfD, cfg.signs, cfg.fmSliceMode);
    say('Field map (%s, %d echoes, TE = %s ms, %d slice(s)): %.0f%% of the DMI voxels it covers contain measured 1H pixels, rest filled from neighbours', ...
        fmUsed, numel(TEF), mat2str(round(TEF*1e5)/100), size(f1H,3), 100*fracMeas);
    if numel(fmSl) < Nz
        if strcmp(cfg.fmSliceMode, 'copy')
            say('   single-slice field map: in-plane map at DMI slice %d (nearest) copied to all %d DMI slices', fmSl, Nz);
        else
            say('   single-slice field map: B0 correction only on DMI slice %d (nearest), other slices B0 = 0', fmSl);
        end
    end
    for p = 1:nPh
        imgCs{p} = imgCs{p} .* exp(-1i*2*pi*fmapD .* reshape(TE,1,1,1,1,[]));
    end
    fm = struct('used', true, 'method', fmUsed, 'f1H', f1H, 'valid', validF, 'mag', magF, 'TE', TEF, 'dmiSlices', fmSl, ...
                'scan', scanF, 'f0', f0F, 'carrierOffset', f0F*gyro2H/gyro1H - f0D);
    clear imgF kF
else
    say('No field map selected: B0 = 0 assumed');
end
% signal voxels: echo-RMS SNR > 5 of the phase-summed images (each phase is in noise-SD units)
sigvox = sqrt(sum(abs(sum(imgEcho, 5)).^2, 4) / Ne) / sqrt(nPh) > 5;
b0dist = struct('b0', fmapD(sigvox), 'sigma', fsigD(sigvox), 'TR', cfg.TR, 'f0', f0D, ...
                'ppmCarrier', cfg.ppmCarrier, 'file', cfg.dmiFile);

% ===================== 4. species fit (per cardiac phase) =====================
progressFcn(0.6, sprintf('Species fit (%s) ...', cfg.fitMethod));
nS = size(cfg.species,1);
sp = struct('name', cfg.species(:,1), 'ppm', cfg.species(:,2), 'T1', cfg.species(:,3), 'T2', cfg.species(:,4));
if ischar(cfg.intravoxel), sigV = fsigD; else, sigV = cfg.intravoxel * ones(Nr,Np,Nz); end
maps = repmat({zeros(Nr, Np, Nz, nPh)}, 1, nS);
residual = zeros(Nr, Np, Nz, nPh);
profile = {};
if strcmp(cfg.fitMethod, 'bssfp'), profile = maps; end
outParams = cell(1, nPh);
for p = 1:nPh
    imgC = imgCs{p};
    switch cfg.fitMethod
        case {'bssfp', 'gre'}
            if size(imgC,4) > 1, error('fitMethod %s needs coil-combined data (coilComb = ''walsh'')', cfg.fitMethod); end
            fit = fitSpecies(imgC, TE, fmapD, sigV, sp, f0D, cfg);
            o = struct();
            o.species  = struct('name', {sp.name}, 'amps', fit.amps);
            o.fiterror = fit.res;
            o.fmap     = fit.fmap;
            o.profile  = fit.profile;
            say('Fit (%s)%s: noise check median sqrt(residual/(Ne-nS)) = %.2f  (1 = pure noise in SNR units)', ...
                cfg.fitMethod, phaseTag(p, nPh), fit.noiseCheck);
            if strcmp(cfg.fitMethod, 'bssfp')
                for s = 1:nS, profile{s}(:,:,:,p) = fit.profile{s}; end
                if p == 1
                    say('   (%d voxels with mean echo SNR > 5)', nnz(sigvox));
                    for s = 1:nS
                        say('   %-12s profile < %.2f in %4.1f%% of them', sp(s).name, cfg.minProfile, ...
                            100*mean(fit.profile{s}(sigvox) < cfg.minProfile));
                    end
                end
            end
        case 'toolbox'
            data = struct('images', single(imgC), 'TE', TE(:).', 'FieldStrength', f0D/1e6/42.576, 'PrecessionIsClockwise', 1);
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
            o = fw_i2cm0c_3pluspoint_tsaojiang(data, algo);
        otherwise, error('unknown fitMethod %s', cfg.fitMethod);
    end
    for s = 1:nS, maps{s}(:,:,:,p) = reshape(abs(double(o.species(s).amps)), Nr, Np, Nz); end
    residual(:,:,:,p) = reshape(abs(double(o.fiterror)), Nr, Np, Nz);
    outParams{p} = o;
end
if nPh == 1, outParams = outParams{1}; end
clear imgCs

% ===================== 5. overlay on 1H =====================
ov = struct('used', false);
maps1H = {}; A = [];
if useAnat
    progressFcn(0.85, 'Overlay on 1H ...');
    anat = loadAnatomy(anatFiles);
    say('--- 1H: %d slice(s), %d x %d', size(anat.img,3), size(anat.img,1), size(anat.img,2));
    ov = overlayOn1H(maps, anat, geoD, voxD, cfg);
    ov.anatGeo = anat.geo; ov.anatTime = anat.time;
    if ~isempty(anat.time), say('     1H acquired %s', anat.time); end
    say('%s', ov.msg);
    maps1H = ov.maps; A = anat.img;
end

% ===================== result =====================
res.cfg      = cfg;
res.TE       = TE;
res.voxD     = voxD;
res.f0       = f0D;
res.nPhases  = nPh;
res.imgEcho  = imgEcho;           % [Nr Np Nz Ne nPh] coil-combined, before B0 demodulation
res.fm       = fm;                % 1H field map on its own grid
res.fmapD    = fmapD;             % 2H voxel-mean B0 [Hz]
res.fsigD    = fsigD;             % 2H intravoxel SD [Hz]
res.names    = cfg.species(:,1).';
res.maps     = maps;              % species amplitude maps [Nr Np Nz nPh]
res.residual = residual;          % [Nr Np Nz nPh]
res.profile  = profile;
res.overlay  = ov;
res.scan     = scanD;             % DMI scan time / centre frequency (DMI_scanInfo)
res.sigvox   = sigvox;            % voxels with mean echo SNR > 5
res.b0dist   = b0dist;

if ~isempty(cfg.outFile)
    progressFcn(0.95, 'Saving ...');
    save(cfg.outFile, 'cfg', 'outParams', 'maps', 'maps1H', 'A', 'geoD', 'voxD', 'TE', 'fmapD', 'fsigD', 'b0dist', 'res', '-v7.3');
    say('Saved %s', cfg.outFile);
end
progressFcn(1, 'Done');
end

function s = phaseTag(p, n)
if n > 1, s = sprintf(' [phase %d/%d]', p, n); else, s = ''; end
end

%% =====================================================================
%%                          CONFIG
%% =====================================================================
function cfg = defaultCfg()
cfg.dmiFile  = '';
cfg.fmFile   = '';
cfg.anatFile = '';
cfg.outFile  = '';
cfg.rep        = 1;
cfg.sumPhs     = true;
cfg.fermi      = [0.45 20];
cfg.zf         = [2 2 1];
cfg.removeOS   = true;
cfg.prewhiten  = true;
cfg.coilComb   = 'walsh';
cfg.sensSmooth = 5;
cfg.usePSD     = false;
cfg.fmMethod    = 'auto';
cfg.fmEchoes    = [];
cfg.fmSmooth    = 0;
cfg.fmMaskFrac  = 0.02;
cfg.fmCoherence = 0.8;
cfg.fmSliceMode = 'nearest';   % single-slice field map, multi-slice DMI: 'nearest' (only that DMI slice) | 'copy' (all slices)
cfg.fitMethod  = 'gre';      % 'gre' (known B0, signal units) | 'bssfp' (M0, profile-corrected) | 'toolbox'
cfg.ppmCarrier = 4.8;
cfg.species    = {'water',       4.8,  0.320, 0.032;
                  'fat/lactate', 1.3,  0.297, 0.061;
                  'glucose',     3.8,  0.064, 0.032};
cfg.TR         = [];
cfg.flip       = 60;          % [deg] own coil, own calibration (the protocol's 90 deg is not the real flip); [] = header
cfg.intravoxel = 'fieldmap';
cfg.b0Refine   = [];
cfg.minProfile = 0.3;
cfg.T2starCorr = 0;
cfg.signs      = [1 1 1];
cfg.ovScale    = 0.8;
cfg.ovThresh   = 0;
end

function cfg = fillDefaults(cfg)
d = defaultCfg(); f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end
end
end

function logLine(logFcn, varargin)
s = sprintf(varargin{:});
fprintf('%s\n', s);
if ~isempty(logFcn), logFcn(s); end
end

%% =====================================================================
%%                          LOCAL FUNCTIONS (from DMI_pipeline.m)
%% =====================================================================

function [k, tw, noise, multiSlice, kvar] = readKspace(file, sumPhs, rep)
tw = mapVBVD(file);
noise = [];
if ~iscell(tw), tw = {tw}; end
for i = 1:numel(tw)
    if isfield(tw{i}, 'noise')
        tw{i}.noise.flagRemoveOS = false;
        n  = tw{i}.noise(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:,:);
        nc = size(n, 2);
        noise = reshape(permute(n, [2 1 3:ndims(n)]), nc, []).';
    end
end
tw = tw{end};
tw.image.flagRemoveOS  = false;
tw.image.flagDoAverage = true;
k = tw.image(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:,:);
% -> k [Col Lin Par Cha Eco Phs]; Phs = 1 if sumPhs (summed), else every cardiac phase
k = sum(k, 11);
if sumPhs, k = sum(k, 7); end
k = k(:,:,:,:,:,1,:,:,rep,1,1);                    % Col Cha Lin Par Sli 1 Phs Eco
sz = size(k); sz(end+1:8) = 1;
k = reshape(k, sz([1 2 3 4 5 7 8]));               % Col Cha Lin Par Sli Phs Eco
multiSlice = sz(5) > 1 && sz(4) == 1;
if multiSlice
    k = permute(k, [1 3 5 2 7 6 4]);               % Col Lin Sli Cha Eco Phs
else
    k = permute(k(:,:,:,:,1,:,:), [1 3 4 2 7 6 5]); % Col Lin Par Cha Eco Phs
end
nPh = size(k, 6);
im  = tw.image;
L   = im.Lin(:) - im.skipLin;  Pq = im.Par(:) - im.skipPar;
Ph  = im.Phs(:);
kvar = zeros(1, size(k,2), size(k,3), nPh);
for p = 1:nPh
    sel = im.Eco(:) == 1 & im.Rep(:) == rep & im.Sli(:) == 1;
    if ~sumPhs, sel = sel & Ph == p; end
    [u, ~, ic] = unique([L(sel) Pq(sel) reshape(im.Seg(sel), [], 1) Ph(sel)], 'rows');
    cnt = accumarray(ic, 1);
    kv  = accumarray(u(:,1:2), 1./cnt, [max(size(k,2), max(u(:,1))) max(size(k,3), max(u(:,2)))]);
    kvar(1,:,:,p) = reshape(kv(1:size(k,2), 1:size(k,3)), [1 size(k,2) size(k,3)]);
end
end

function [k, vox] = prepKspace(k, tw, multiSlice)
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
ms = isfield(cfg, 'multiSlice') && cfg.multiSlice;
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
        img = fftshift(fft(ifftshift(img, d), [], d), d);
    end
end
img = img / sqrt(size(img,1)*size(img,2)*(use3*size(img,3) + ~use3));
if cfg.removeOS
    n = size(img,1); img = img(round(n/4)+1:round(3*n/4), :, :, :, :);
end
end

function [Psi, src] = noiseCovariance(noise, img)
if ~isempty(noise) && size(noise,2) == size(img,4)
    src = 'noise scan';
    X = noise;
else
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
sz = size(img); sz(end+1:5) = 1;
x = reshape(permute(img, [4 1 2 3 5]), sz(4), []);
img = permute(reshape(M * x, [size(M,1) sz([1 2 3 5])]), [2 3 4 1 5]);
end

function s = imgNoiseStd(kvar, Ncol, tw, vox, cfg)
sd = repmat(sqrt(kvar), [Ncol 1 1]);
sd = prepKspace(sd, tw, false);
n  = sd .* (randn(size(sd)) + 1i*randn(size(sd))) / sqrt(2);
im = kspace2img(n, vox, cfg);
s  = sqrt(mean(abs(im(:)).^2));
end

function [c, w] = walshCombine(img, n)
[Nr, Np, Nz, Nc, ~] = size(img);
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
[~, iref] = max(pw);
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

function [f, mag, valid, method, msg] = fieldmap1H(img, TE, f0, cfg)
ech = cfg.fmEchoes; if isempty(ech), ech = 1:size(img,5); end
method = cfg.fmMethod; msg = '';
if strcmp(method, 'auto')
    if numel(ech) >= 3, method = 'dixon'; else, method = 'phasediff'; end
end
switch method
    case 'phasediff'
        e1 = ech(1); e2 = ech(2);
        z12 = sum(conj(img(:,:,:,:,e1)) .* img(:,:,:,:,e2), 4);
        if cfg.fmSmooth > 0, z12 = boxSmooth(z12, cfg.fmSmooth); end
        f   = angle(z12) / (2*pi*(TE(e2)-TE(e1)));
        mag = sqrt(sum(abs(img(:,:,:,:,e1)).^2, 4));
    case 'dixon'
        if numel(ech) < 3, error('fmMethod dixon needs >= 3 echoes (field map has %d)', numel(ech)); end
        c = walshCombine(img(:,:,:,:,ech), 3);
        [f, mag, msg] = dixonFieldmap(c, TE(ech), f0);
    otherwise, error('unknown fmMethod %s', method);
end
z = sum(conj(img(:,:,:,:,ech(1))) .* img(:,:,:,:,ech(2)), 4);
coh = abs(convn(z, ones(3), 'same')) ./ (convn(abs(z), ones(3), 'same') + eps);
t = sort(mag(:)); ref = t(max(1, round(0.99*numel(t))));
valid = mag > cfg.fmMaskFrac * ref & coh > cfg.fmCoherence;
end

function [f, mag, msg] = dixonFieldmap(c, TE, f0)
TE = TE(:).'; Ne = numel(TE);
fatppm = [-3.80 -3.40 -2.60 -1.94 -0.39 0.60]; fatamp = [0.087 0.693 0.128 0.004 0.039 0.048];
d.images = c; d.TE = TE; d.FieldStrength = f0/1e6/42.576; d.PrecessionIsClockwise = 1;
a.Verbose = 0;
a.species(1).name = 'water'; a.species(1).frequency = 0;      a.species(1).relAmps = 1;
a.species(2).name = 'fat';   a.species(2).frequency = fatppm; a.species(2).relAmps = fatamp;
o = fw_i2cm0c_3pluspoint_tsaojiang(d, a);
dTE = median(diff(sort(TE)));
finit = -angle(o.phasemap) / (2*pi*dTE);
A = [ones(Ne,1), exp(1i*2*pi*TE(:)*(fatppm*f0/1e6)) * fatamp(:)];
P = eye(Ne) - A*pinv(A);
S = reshape(c, [], Ne);
mag = sqrt(sum(abs(S).^2, 2));
t = sort(mag); m = mag > 0.05*t(max(1, round(0.99*numel(t))));
res = @(Ss, ff) sum(abs((Ss .* exp(-1i*2*pi*ff(:)*TE)) * P.').^2, 2);
offs = (-0.5:1/180:0.5-1/180) / dTE;
cost = arrayfun(@(o) sum(res(S(m,:), finit(m) + o)), offs);
[~, ib] = min(cost);
f = finit(:) + offs(ib);
msg = sprintf('Dixon field map: toolbox phasemap offset = %.1f Hz (calibrated)', offs(ib));
loc = linspace(-0.05, 0.05, 21) / dTE;
sz = size(o.phasemap); sz(end+1:3) = 1;
C = zeros(numel(f), numel(loc));
for q = 1:numel(loc)
    C(:,q) = reshape(convn(reshape(res(S, f + loc(q)), sz), ones(3,3)/9, 'same'), [], 1);
end
[~, iq] = min(C, [], 2);
f = reshape(f + loc(iq).', sz);
mag = reshape(abs(o.species(1).amps) + abs(o.species(2).amps), sz);
end

function P = fmPixelCoords(tw, sz, vox, multiSlice, s)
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

function [fm, fs, fracMeas, sl] = fieldmapToDMI(f, mag, valid, P, geoD, voxD, szD, zf, s, sliceMode)
% single-slice field map on a multi-slice DMI grid: the map is projected
% in-plane onto the nearest DMI slice only ('nearest': other slices B0 = 0)
% or that in-plane map is copied to every DMI slice ('copy')
szD(end+1:3) = 1;
[I, J, K] = pat2idx(geoD, voxD, szD, s, P);
if size(f, 3) == 1 && szD(3) > 1
    sl = min(max(round(median(K(valid(:)))), 1), szD(3));
    if ~isfinite(sl), sl = round(szD(3)/2); end
    [fm2, fs2, fracMeas] = fieldmapToDMI(f, mag, valid, P, geoD, voxD, [szD(1) szD(2) 1], [zf(1) zf(2) 1], s, sliceMode);
    fm = zeros(szD); fs = zeros(szD);
    if strcmp(sliceMode, 'copy')
        fm = repmat(fm2, 1, 1, szD(3)); fs = repmat(fs2, 1, 1, szD(3));
    else
        fm(:,:,sl) = fm2; fs(:,:,sl) = fs2;
    end
    return
end
sl = 1:szD(3);
if szD(3) == 1, K = ones(size(K)); end            % 2D DMI: ignore through-plane offset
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

function fit = fitSpecies(img, TE, fmap, fsig, sp, f0, cfg)
[Nr, Np, Nz, ~, Ne] = size(img); Nv = Nr*Np*Nz; nS = numel(sp);
S   = reshape(img, Nv, Ne);
fB  = fmap(:); sg = fsig(:); TE = TE(:).';
dfs = ([sp.ppm] - cfg.ppmCarrier) * f0/1e6;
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
% sPosition is relative to the (moved) table; DICOM patient coordinates add
% the table position (e.g. lGlobalTablePosTra = -70 mm in 20240801_DP)
geo.table = [tablePos(tw, 'lGlobalTablePosSag'); tablePos(tw, 'lGlobalTablePosCor'); tablePos(tw, 'lGlobalTablePosTra')];
geo.pos = geo.pos + geo.table;
gs = [getf(sl,'sNormal','dSag'); getf(sl,'sNormal','dCor'); getf(sl,'sNormal','dTra')];
[geo.gp, geo.gr, geo.gs] = calcPRS(gs, getf(sl,'dInPlaneRot'));
end

function v = tablePos(tw, f)
v = 0;
if isfield(tw.hdr, 'Dicom') && isfield(tw.hdr.Dicom, f) && isnumeric(tw.hdr.Dicom.(f)) && ~isempty(tw.hdr.Dicom.(f))
    v = double(tw.hdr.Dicom.(f));
end
end

function [gp, gr, gs] = calcPRS(gs, phi)
gs = gs(:) / norm(gs);
o = find(abs(gs) == max(abs(gs)), 1, 'last');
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

%% ---------------- 1H DICOM + overlay ----------------
function anat = loadAnatomy(files)
% one or more DICOM files (single- or multi-frame) -> slices sorted along the normal
imgs = {}; geos = {}; anat.time = '';
for f = 1:numel(files)
    info = dicominfo(files{f});
    if f == 1
        try, anat.time = datestr(datenum([info.AcquisitionDate info.AcquisitionTime(1:6)], 'yyyymmddHHMMSS'), 'yyyy-mm-dd HH:MM:SS'); catch, end
    end
    X = double(dicomread(info));
    if isfield(info, 'SamplesPerPixel') && info.SamplesPerPixel == 3
        X = squeeze(mean(X, 3));          % RGB -> gray, [H W (frames)]
    else
        X = reshape(X, size(X,1), size(X,2), []);
    end
    for q = 1:size(X,3)
        imgs{end+1} = X(:,:,q); %#ok<AGROW>
        geos{end+1} = dcmGeom(info, q); %#ok<AGROW>
    end
end
sz0 = size(imgs{1});
keep = cellfun(@(x) isequal(size(x), sz0), imgs);
imgs = imgs(keep); geos = geos(keep);
nrm = cross(geos{1}.r, geos{1}.c);
pos = cellfun(@(g) nrm.'*g.ipp, geos);
[pos, o] = sort(pos);
[~, u] = unique(round(pos*100)/100, 'stable');   % drop duplicated positions
o = o(u);
anat.img = cat(3, imgs{o});
anat.geo = [geos{o}];
anat.pos = pos(u);
end

function g = dcmGeom(info, frame)
if nargin < 2, frame = 1; end
if isfield(info, 'ImagePositionPatient')
    ipp = info.ImagePositionPatient; iop = info.ImageOrientationPatient; ps = info.PixelSpacing;
else
    fr = info.PerFrameFunctionalGroupsSequence.(sprintf('Item_%d', frame));
    sh = info.SharedFunctionalGroupsSequence.Item_1;
    ipp = fr.PlanePositionSequence.Item_1.ImagePositionPatient;
    if isfield(fr,'PlaneOrientationSequence'), s = fr; else, s = sh; end
    iop = s.PlaneOrientationSequence.Item_1.ImageOrientationPatient;
    if isfield(fr,'PixelMeasuresSequence'), s = fr; else, s = sh; end
    ps = s.PixelMeasuresSequence.Item_1.PixelSpacing;
end
g.ipp = ipp(:); g.r = reshape(iop(1:3),3,1); g.c = reshape(iop(4:6),3,1); g.ps = ps(:);
end

function ov = overlayOn1H(maps, anat, geoD, voxD, cfg)
% Resample DMI maps [Nr Np Nz nPh] onto 1H pixels (patient coordinates).
%  several 1H slices: one overlay per 1H slice (true 3D position)  -> mode '1H'
%  one 1H slice     : every DMI slice drawn in-plane (translated) on that
%                     image; the slider starts at the DMI slice nearest
%                     to the 1H plane                              -> mode 'DMI'
szD = size(maps{1}); szD(end+1:4) = 1; nPh = szD(4); szD = szD(1:3);
[H, Wd, nA] = size(anat.img);
nS = numel(maps);
[cc, rr] = meshgrid(0:Wd-1, 0:H-1);
ov.used = true; ov.anat = anat.img; ov.names = cfg.species(:,1).';
if nA > 1 || szD(3) == 1
    ov.mode = '1H';
    ov.maps = repmat({zeros(H, Wd, nA, nPh)}, 1, nS);
    ov.labels = cell(1, nA); dz = zeros(1, nA);
    ov.I = zeros(H, Wd, nA, 'single'); ov.J = ov.I; ov.K = ov.I;
    for a = 1:nA
        g = anat.geo(a);
        P = g.ipp + g.r*(cc(:).'*g.ps(2)) + g.c*(rr(:).'*g.ps(1));
        [I, J, K] = pat2idx(geoD, voxD, szD, cfg.signs, P);
        for s = 1:nS
            for p = 1:nPh
                if szD(3) > 1, v = interp3(maps{s}(:,:,:,p), J, I, K, 'linear', 0);
                else,          v = interp2(maps{s}(:,:,1,p), J, I, 'linear', 0);
                end
                ov.maps{s}(:,:,a,p) = reshape(v, H, Wd);
            end
        end
        ov.I(:,:,a) = reshape(I, H, Wd); ov.J(:,:,a) = reshape(J, H, Wd); ov.K(:,:,a) = reshape(K, H, Wd);
        dz(a) = mean(K(:));
        ov.labels{a} = sprintf('1H slice %d/%d  (DMI slice position %.1f)', a, nA, dz(a));
    end
    if szD(3) == 1
        ov.msg = sprintf('1H plane offset from DMI slice: %s mm', mat2str(round(abs(dz-1)*voxD(3)*10)/10));
        [dmin, ov.z0] = min(abs(dz - 1));            % 1H slice closest to the DMI slice
        if dmin * voxD(3) > voxD(3)/2
            ov.msg = sprintf(['%s\nWARNING: the 1H plane lies %.1f mm from the DMI slice centre, outside the %.1f mm ', ...
                'DMI slice -> overlay anatomy does not match. Choose a 1H image at the DMI slice position.'], ov.msg, dmin*voxD(3), voxD(3));
        end
    else
        ov.msg = sprintf('%d 1H slices, overlay sampled at their 3D positions', nA);
        ov.z0 = ceil(nA/2);
    end
    ov.kz = mean(dz);
else
    ov.mode = 'DMI';
    g = anat.geo(1);
    P = g.ipp + g.r*(cc(:).'*g.ps(2)) + g.c*(rr(:).'*g.ps(1));
    [I, J, K] = pat2idx(geoD, voxD, szD, cfg.signs, P);
    kz = mean(K(:));
    ov.kz = kz;
    ov.z0 = min(max(round(kz), 1), szD(3));
    ov.I = single(reshape(I, H, Wd)); ov.J = single(reshape(J, H, Wd)); ov.K = single(reshape(K, H, Wd));
    ov.maps = repmat({zeros(H, Wd, szD(3), nPh)}, 1, nS);
    ov.labels = cell(1, szD(3));
    for z = 1:szD(3)
        for s = 1:nS
            for p = 1:nPh
                ov.maps{s}(:,:,z,p) = reshape(interp2(maps{s}(:,:,z,p), J, I, 'linear', 0), H, Wd);
            end
        end
        if z == ov.z0, tag = '  <- nearest to the 1H plane'; else, tag = sprintf('  (%.0f mm from the 1H plane, shown translated)', abs(z - kz)*voxD(3)); end
        ov.labels{z} = sprintf('DMI slice %d/%d%s', z, szD(3), tag);
    end
    ov.msg = sprintf('single 1H slice: 1H plane lies at DMI slice %.1f; the other DMI slices are drawn translated onto it', kz);
end
ov.vmax = max(cellfun(@(x) max(x(:)), ov.maps));
end
