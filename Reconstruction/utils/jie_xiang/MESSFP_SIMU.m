%% MESSFP_SIMU.m  -  echo-spacing / carrier / phase-cycling optimisation for ME-bSSFP 2H DMI
% Jie Xiang @Yale MRRC, based on Dana Peters's NSA code (10/25/2023)
% Rewritten 11/2026: real ME-bSSFP signal (needs bssfp_signal.m),
%                    measured B0 distribution, carrier sweep, LC-SSFP
%
% Figures of merit vs echo spacing dTE:
%   (1) classic NSA       : every species has amplitude 1 at every echo
%   (2) bSSFP NSA (per TR): true echo amplitudes per unit M0 =
%                           steady-state level x bSSFP profile (per species)
%                           x T2 decay x intravoxel dephasing / TR/2 refocus.
%                           TR grows with dTE (echoes must fit into one TR).
%   (3) SNR per unit time : sqrt(NSA / TR)   (fixed scan time -> # averages ~ 1/TR)
%
% CRB for a linear model with known B0 (B0 comes from the 1H field map):
%   s = A * rho + noise,  A(n,j) = signal of species j at echo n per unit M0,
%   noise complex Gaussian, variance sigma^2 per echo
%   Cov(rho_hat) = sigma^2 * (A^H A)^-1        (least squares = CRB here)
%   NSA_j        = 1 / [ (A^H A)^-1 ]_jj        (classic: max = numechoes)
%
% Phase cycling (LC-SSFP, Vasanawala 1999): K separate bSSFP scans with RF
% phase increments dphi_c (e.g. 0/90/180/270 deg), same total scan time, so
% each scan gets 1/K of the averages.
%   joint fit   : all K x Ne echoes in one fit, F = sum_c A_c^H A_c,
%                 efficiency = sqrt(NSA / (K*TR))   (best possible use of the data)
%   complex sum : s_LC = sum_c s_c, then fit (noise variance K), the classic
%                 "linear combination" that removes the banding
clear; close all; clc

%% ---------------- scanner / species ----------------
B0    = 2.89;             % Vida "3T"
gamma = 6.536;            % 2H MHz/T
f0    = gamma*B0;         % Hz per ppm
ppmCarrier = 4.8;         % RF carrier (scanner centre frequency) -> water

%           name      ppm   T1[s]   T2[s]  (2H, approx. brain values, De Feyter 2018;
species = {'water',   4.8,  0.320,  0.032;  %  verify for muscle / your field)
           'glucose', 3.8,  0.064,  0.032;
           'lactate', 1.3,  0.297,  0.061};
% species(4,:) = {'glx', 2.4, 0.146, 0.037};   % later
nS    = size(species,1);
names = species(:,1).';
ppm   = cell2mat(species(:,2));

%% ---------------- sequence ----------------
numechoes = 5;
alpha     = 60;           % flip angle [deg]
% TR needed for the echo train (echoes symmetric around TR/2, monopolar):
%   readout per echo  Tread = dTE - tFly
%   TR = (N-1)*dTE + 2*(tPre + Tread/2) = N*dTE + 2*tPre - tFly
tPre = 1.0e-3;            % RF half duration + prephaser [s]
tFly = 0.6e-3;            % flyback between monopolar readouts [s]
fixedTR = [];             % e.g. 0.034 to compare at a fixed TR instead
dTEprotocol = 6.22e-3;    % current protocol (MID183) for comparison
phaseCycles = [0 90 180 270];   % LC-SSFP RF phase increments [deg]

%% ---------------- voxel B0 distribution ----------------
% 'measured': 2H voxel-mean B0 (relative to the scan carrier) and intravoxel
%             SD of the voxels with signal, saved by DMI_pipeline (b0dist)
% 'uniform' : b0Offsets x sigmaB0 (assumption, no data)
b0Source  = 'measured';
b0File    = 'DMI_result.mat';
b0Offsets = -15:1:15;     % [Hz] used for 'uniform'
sigmaB0   = 4;            % [Hz] used for 'uniform'
readoutBonus = true;      % also plot: noise var ~ 1/Tread (BW scales with dTE)

if strcmp(b0Source, 'measured') && exist(b0File, 'file')
    S = load(b0File, 'b0dist');
    voxB0  = S.b0dist.b0(:);
    voxSig = S.b0dist.sigma(:);
    b0Label = sprintf('measured (%d voxels)', numel(voxB0));
else
    if strcmp(b0Source, 'measured'), warning('%s not found -> uniform B0 offsets', b0File); end
    voxB0  = b0Offsets(:);
    voxSig = sigmaB0 * ones(size(voxB0));
    b0Label = sprintf('uniform %g..%g Hz, sigma %g Hz', b0Offsets(1), b0Offsets(end), sigmaB0);
end
nV = numel(voxB0);
fprintf('B0 distribution: %s\n  voxel mean B0: median %.1f Hz, range %.1f..%.1f Hz\n  intravoxel SD : median %.1f Hz, range %.1f..%.1f Hz\n', ...
        b0Label, median(voxB0), min(voxB0), max(voxB0), median(voxSig), min(voxSig), max(voxSig));

%% ---------------- sweep over dTE ----------------
dTEs = (1:0.1:12)*1e-3;
nD   = numel(dTEs);
k0   = (1:numechoes) - (numechoes+1)/2;               % echo index around centre
trOf = @(dTE) iff(isempty(fixedTR), numechoes*dTE + 2*tPre - tFly, fixedTR);

NSA_classic = nan(nD, nS);
NSA_bssfp   = nan(nD, nS);
eff = nan(nD, nS); effWorst = eff; effBonus = eff;     % bSSFP 0/180
effLC = eff; effLCworst = eff; effSum = eff;            % LC-SSFP
TRs = nan(nD, 1);
for d = 1:nD
    dTE = dTEs(d); TR = trOf(dTE); TRs(d) = TR;
    TE  = TR/2 + k0*dTE;
    if TE(1) < tPre, continue; end
    Tread = dTE - tFly;
    dfs = (ppm - ppmCarrier) * f0;

    A = exp(1i*2*pi*TE(:)*dfs(:).');                    % (1) classic
    NSA_classic(d,:) = 1 ./ real(diag(pinv(A'*A)));

    [nsa, nsaLC, nsaSum] = crbVoxels(TE, TR, dfs, voxB0, voxSig, species, alpha, phaseCycles);
    K = numel(phaseCycles);
    NSA_bssfp(d,:)  = mean(nsa, 1);
    eff(d,:)        = mean(sqrt(nsa / TR), 1);
    effWorst(d,:)   = min(sqrt(nsa / TR), [], 1);
    effBonus(d,:)   = mean(sqrt(nsa * Tread / TR), 1);
    effLC(d,:)      = mean(sqrt(nsaLC / (K*TR)), 1);
    effLCworst(d,:) = min(sqrt(nsaLC / (K*TR)), [], 1);
    effSum(d,:)     = mean(sqrt(nsaSum / (K*TR)), 1);
end

% one common dTE: maximise the worst species (each normalised to its own optimum)
[~, iC] = max(NSA_classic, [], 1); [~, iE] = max(eff, [], 1); [~, iB] = max(effBonus, [], 1);
[~, iBest] = max(min(eff ./ max(eff, [], 1), [], 2));
dTEbest = dTEs(iBest);
[~, iProt] = min(abs(dTEs - dTEprotocol));

x = dTEs*1e3;
fprintf('\n%-10s %12s %16s %22s\n', 'species', 'classic NSA', 'bSSFP SNR/time', 'bSSFP + readout bonus');
for j = 1:nS
    fprintf('%-10s %9.1f ms %13.1f ms %19.1f ms\n', names{j}, x(iC(j)), x(iE(j)), x(iB(j)));
end
fprintf('common best dTE (max of worst species): %.1f ms, TR %.1f ms\n', dTEbest*1e3, TRs(iBest)*1e3);
fprintf('\nSNR efficiency relative to bSSFP at its own optimum (mean over voxels):\n');
fprintf('%-10s %13s %13s %15s %14s %24s\n', 'species', sprintf('0/180 %.1fms', dTEprotocol*1e3), ...
        sprintf('0/180 %.1fms', dTEbest*1e3), sprintf('LCjoint %.1fms', dTEbest*1e3), ...
        sprintf('LCsum %.1fms', dTEbest*1e3), 'LCjoint at its own best');
for j = 1:nS
    m = max(eff(:,j)); [mLC, iLC] = max(effLC(:,j));
    fprintf('%-10s %13.2f %13.2f %15.2f %14.2f %17.2f (%.1fms)\n', names{j}, eff(iProt,j)/m, eff(iBest,j)/m, ...
            effLC(iBest,j)/m, effSum(iBest,j)/m, mLC/m, x(iLC));
end
fprintf('worst voxel / mean, at dTE %.1f ms:  bSSFP %s   LC joint %s\n', dTEbest*1e3, ...
        mat2str(round(effWorst(iBest,:)./eff(iBest,:)*100)/100), mat2str(round(effLCworst(iBest,:)./effLC(iBest,:)*100)/100));

%% ---------------- carrier sweep at dTEbest ----------------
carriers = 0.5:0.02:6;                    % ppm
effCar = zeros(numel(carriers), nS); effCarLC = effCar; effCarW = effCar;
TR = trOf(dTEbest); TE = TR/2 + k0*dTEbest;
for c = 1:numel(carriers)
    dfs = (ppm - carriers(c)) * f0;
    [nsa, nsaLC] = crbVoxels(TE, TR, dfs, voxB0, voxSig, species, alpha, phaseCycles);
    effCar(c,:)   = mean(sqrt(nsa / TR), 1);
    effCarW(c,:)  = min(sqrt(nsa / TR), [], 1);
    effCarLC(c,:) = mean(sqrt(nsaLC / (numel(phaseCycles)*TR)), 1);
end
[~, iCar] = max(min(effCar ./ max(effCar, [], 1), [], 2));
fprintf('\ncarrier sweep at dTE %.1f ms: best common carrier %.2f ppm (now %.2f)\n', dTEbest*1e3, carriers(iCar), ppmCarrier);
i48 = find(abs(carriers - ppmCarrier) < 1e-6, 1);
fprintf('  efficiency at best carrier / at %.1f ppm: %s\n', ppmCarrier, mat2str(round(effCar(iCar,:)./effCar(i48,:)*100)/100));

%% ---------------- plots ----------------
col = lines(nS);
figure('Name','ME-bSSFP design','Position',[60 40 1400 1000]);
tiledlayout(3,3,'TileSpacing','compact');

nexttile; hold on
for j = 1:nS, plot(x, NSA_classic(:,j), 'Color', col(j,:), 'LineWidth', 1.5); end
grid on; xlabel('echo spacing (ms)'); ylabel('NSA'); legend(names,'Location','best');
title(sprintf('(1) classic NSA, %d echoes', numechoes));

nexttile; hold on
for j = 1:nS, plot(x, NSA_bssfp(:,j) ./ max(NSA_bssfp(:,j)), 'Color', col(j,:), 'LineWidth', 1.5); end
grid on; xlabel('echo spacing (ms)'); ylabel('normalised');
title('(2) bSSFP NSA per TR (true amplitudes)');

nexttile; hold on
for j = 1:nS
    plot(x, eff(:,j) ./ max(eff(:,j)), '-', 'Color', col(j,:), 'LineWidth', 1.5);
    plot(x, effWorst(:,j) ./ max(eff(:,j)), ':', 'Color', col(j,:), 'LineWidth', 1);
    if readoutBonus, plot(x, effBonus(:,j) ./ max(effBonus(:,j)), '--', 'Color', col(j,:), 'LineWidth', 1); end
end
xline(dTEbest*1e3, 'k-'); xline(dTEprotocol*1e3, 'k:');
grid on; xlabel('echo spacing (ms)'); ylabel('normalised SNR / \surd time');
title({'(3) SNR efficiency (0/180)', '- mean, : worst voxel, -- readout bonus'});

% echo amplitudes at best dTE and protocol dTE (median intravoxel SD)
dTEshow = [dTEbest dTEprotocol];
for q = 1:2
    dTE = dTEshow(q); TR = trOf(dTE);
    TE = TR/2 + k0*dTE; tt = linspace(0, TR, 200);
    nexttile; hold on
    for j = 1:nS
        p = sp(species, j, TR, alpha, median(voxSig));
        dfj = (ppm(j) - ppmCarrier)*f0;
        plot(tt*1e3, abs(bssfp_signal(tt, dfj, p)), '-', 'Color', col(j,:));
        plot(TE*1e3, abs(bssfp_signal(TE, dfj, p)), 'o', 'Color', col(j,:), 'MarkerFaceColor', col(j,:));
    end
    ylabel('|signal| / M0'); xlabel('time after RF (ms)'); grid on
    title(sprintf('dTE %.1f ms, TR %.1f ms: echo amplitudes', dTE*1e3, TR*1e3));
end

% frequency response of each species at best dTE (its own T1/T2), centre echo
nexttile; hold on
TR = trOf(dTEbest); fr = linspace(-100, 30, 800);
for j = 1:nS
    p = sp(species, j, TR, alpha, 0);
    plot(fr, abs(bssfp_signal(TR/2, fr, p)), '-', 'Color', col(j,:), 'LineWidth', 1.3);
    lc = 0;
    for c = 1:numel(phaseCycles)
        p.dphi = phaseCycles(c)*pi/180; lc = lc + abs(bssfp_signal(TR/2, fr, p)).^2;
    end
    plot(fr, sqrt(lc/numel(phaseCycles)), '--', 'Color', col(j,:), 'LineWidth', 0.8);
    dfj = (ppm(j) - ppmCarrier)*f0;
    xline(dfj, ':', names{j}, 'Color', col(j,:), 'LineWidth', 1.2);
    plot(dfj + voxB0, zeros(nV,1) + 0.005*j, '.', 'Color', col(j,:));   % where the voxels put it
end
xlabel(sprintf('frequency rel. carrier %.1f ppm (Hz)', ppmCarrier)); ylabel('|signal| at TR/2 / M0');
title({sprintf('frequency response, dTE %.1f ms, TR %.1f ms', dTEbest*1e3, TR*1e3), ...
       '- 0/180,  -- LC rms of 4 cycles,  dots: measured voxels'}); grid on

% carrier sweep
nexttile; hold on
for j = 1:nS
    plot(carriers, effCar(:,j) ./ max(effCar(:,j)), '-', 'Color', col(j,:), 'LineWidth', 1.5);
    plot(carriers, effCarW(:,j) ./ max(effCar(:,j)), ':', 'Color', col(j,:));
    plot(carriers, effCarLC(:,j) ./ max(effCar(:,j)), '--', 'Color', col(j,:));
end
for j = 1:nS, xline(ppm(j), '-', names{j}, 'Color', [.6 .6 .6], 'HandleVisibility', 'off'); end
xline(carriers(iCar), 'k-', 'LineWidth', 1.2);
set(gca, 'XDir', 'reverse'); xlabel('carrier (ppm)'); ylabel('SNR / \surd time (norm.)'); grid on
title({sprintf('carrier sweep, dTE %.1f ms', dTEbest*1e3), '- 0/180 mean, : worst voxel, -- LC joint'});

% LC vs 0/180 vs dTE (same scale: bSSFP optimum = 1)
nexttile; hold on
for j = 1:nS
    m = max(eff(:,j));
    plot(x, eff(:,j)/m, '-', 'Color', col(j,:), 'LineWidth', 1.5);
    plot(x, effLC(:,j)/m, '--', 'Color', col(j,:), 'LineWidth', 1.2);
    plot(x, effSum(:,j)/m, ':', 'Color', col(j,:), 'LineWidth', 1.2);
end
grid on; xlabel('echo spacing (ms)'); ylabel('SNR / \surd time (0/180 opt. = 1)');
title({'0/180 vs LC-SSFP (equal scan time)', '- 0/180, -- LC joint fit, : LC complex sum'});

% uniformity: efficiency vs voxel B0 offset at dTEbest (median intravoxel SD)
nexttile; hold on
TR = trOf(dTEbest); TE = TR/2 + k0*dTEbest; bo = (-30:0.5:30).';
dfs = (ppm - ppmCarrier) * f0;
[nsa, nsaLC] = crbVoxels(TE, TR, dfs, bo, median(voxSig)*ones(size(bo)), species, alpha, phaseCycles);
for j = 1:nS
    m = max(eff(:,j));
    plot(bo, sqrt(nsa(:,j)/TR)/m, '-', 'Color', col(j,:), 'LineWidth', 1.5);
    plot(bo, sqrt(nsaLC(:,j)/(numel(phaseCycles)*TR))/m, '--', 'Color', col(j,:), 'LineWidth', 1.2);
end
histogram(voxB0, -30:2:30, 'Normalization', 'probability', 'FaceColor', [.7 .7 .7], 'EdgeColor', 'none');
grid on; xlabel('voxel B0 offset, 2H (Hz)'); ylabel('SNR / \surd time (norm.)');
title({sprintf('B0 sensitivity, dTE %.1f ms', dTEbest*1e3), '- 0/180, -- LC joint, bars: measured voxels'});

%% ---------------- local functions ----------------
function p = sp(species, j, TR, alpha, sigma)
p = struct('TR', TR, 'alpha', alpha, 'T1', species{j,3}, 'T2', species{j,4}, 'sigma', sigma);
end

function [nsa, nsaLC, nsaSum] = crbVoxels(TE, TR, dfs, voxB0, voxSig, species, alpha, cycles)
% NSA per voxel (rows) and species (columns) for 0/180 bSSFP and for
% phase-cycled bSSFP (joint fit and complex sum)
nV = numel(voxB0); nS = numel(dfs); Ne = numel(TE); K = numel(cycles);
S   = zeros(nV, Ne, nS);            % 0/180
SLC = zeros(nV, Ne, nS, K);         % each phase cycle
for j = 1:nS
    p = sp(species, j, TR, alpha, voxSig);
    S(:,:,j) = bssfp_signal(TE, dfs(j) + voxB0, p);
    for c = 1:K
        p.dphi = cycles(c)*pi/180;
        SLC(:,:,j,c) = bssfp_signal(TE, dfs(j) + voxB0, p);
    end
end
nsa = zeros(nV, nS); nsaLC = nsa; nsaSum = nsa;
for v = 1:nV
    A = reshape(S(v,:,:), Ne, nS);
    nsa(v,:) = 1 ./ real(diag(pinv(A'*A)));
    F = zeros(nS); As = zeros(Ne, nS);
    for c = 1:K
        Ac = reshape(SLC(v,:,:,c), Ne, nS);
        F = F + Ac'*Ac; As = As + Ac;
    end
    nsaLC(v,:)  = 1 ./ real(diag(pinv(F)));
    nsaSum(v,:) = 1 ./ real(diag(pinv(As'*As / K)));   % summed noise variance K
end
end

function out = iff(c, a, b)
if c, out = a; else, out = b; end
end
