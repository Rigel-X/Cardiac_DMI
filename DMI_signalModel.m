function M = DMI_signalModel(P)
% M = DMI_signalModel(P)
% bSSFP profiles and NSA of the species model used by DMI_runRecon
% (display / sanity check).
%   P.TE [s] (1 x Ne) of the scan, P.TR [s], P.flip [deg]
%   P.sigma   intravoxel B0 SD [Hz] (default 0)
%   P.b0      frequency offset seen by all species [Hz] (B0 / carrier
%             detuning; default 0) = the vertical line in the profile plot
%   P.names, P.ppm, P.T1, P.T2 (1 x nS)
%   P.ppmCarrier  chemical shift [ppm] on the RF centre frequency
%   P.f0 [Hz], P.nMC Monte Carlo trials per point (0 = none)
%
% Profiles (absolute |Mxy|/M0 per unit M0, NOT normalised per species):
%   M.x          frequency offset applied to all species [Hz]
%   M.prof{j}    |s_j(TE, dfs_j + x)| at echo M.iTE (TE closest to TR/2):
%                species j's profile shifted by its chemical shift dfs_j, so
%                a vertical line at x = b0 gives the signal of every species
%   M.at(j)      value at x = P.b0
%
% NSA vs echo spacing (Ne and TE1 of the scan kept; the readout grows with
% dTE: TR(dTE) = TR + (Ne-1)*(dTE - dTE_scan)):
%   M.dTE [s], M.TRdTE [s]
%   M.nsa.bssfp  bssfp model with each species at x = b0 on its profile.
%                One common reference for all species: at every echo the
%                signal is divided by the largest |Mxy| of any species
%                anywhere on the profile. NSA = Ne only for the strongest
%                species at its profile peak, fully separated; weaker
%                species (lower T2/T1 ratio, off-peak) get less.
%   M.nsa.gre    spoiled GRE, same TR and echoes, every species at its own
%                Ernst angle (steady-state signal per unit M0, T2 decay), on
%                the SAME reference -> compares SNR efficiency with bSSFP
%   M.nsa.classic classic NSA (unit amplitude, no T1/T2/flip): separation only
% NSA vs flip angle at the scan dTE / TR (same reference):
%   M.flip [deg], M.nsaFlip.bssfp, M.nsaFlip.gre (spoiled GRE at that flip),
%   M.nsaFlip.greErnst, M.nsaFlip.classic (1 x nS), M.ernst [deg] per species
%   M.dTEmc, M.nsaMC.*  same from noisy simulated fits (sanity check)
% NSA_j = sigma^2/var(rho_j) = 1/[(A'A)^-1]_jj for unit noise (LS fit with
% known B0, as DMI_runRecon does).
%
% Jie Xiang, Yale MRRC

if ~isfield(P, 'sigma') || isempty(P.sigma), P.sigma = 0; end
if ~isfield(P, 'b0')    || isempty(P.b0),    P.b0 = 0; end
if ~isfield(P, 'nMC')   || isempty(P.nMC),   P.nMC = 0; end
TE = P.TE(:).'; Ne = numel(TE); nS = numel(P.ppm);
M.hzPerPpm = P.f0/1e6;
M.dfs = (P.ppm(:).' - P.ppmCarrier) * M.hzPerPpm;
pp = @(j, TR) struct('TR', TR, 'alpha', P.flip, 'T1', P.T1(j), 'T2', P.T2(j), 'sigma', P.sigma);
refD = NaN; refV = [];          % cache of the common reference (per dTE)

% ---- shifted absolute profiles ----
[~, M.iTE] = min(abs(TE - P.TR/2));
xmax = max(abs(M.dfs)) + 1.2/P.TR;
M.x = linspace(-xmax, xmax, 801).';
M.prof = cell(1, nS); M.at = zeros(1, nS);
for j = 1:nS
    M.prof{j} = abs(bssfp_signal(TE(M.iTE), M.dfs(j) + M.x, pp(j, P.TR)));
    M.at(j)   = abs(bssfp_signal(TE(M.iTE), M.dfs(j) + P.b0, pp(j, P.TR)));
end

% ---- NSA vs echo spacing ----
dTE0 = 0; if Ne > 1, dTE0 = mean(diff(TE)); end
M.dTEscan = dTE0;
M.dTE = linspace(0.3e-3, max(3*dTE0, 4e-3), 120).';
nb = zeros(numel(M.dTE), nS); ng = nb; nc = nb; M.TRdTE = zeros(numel(M.dTE), 1);
for q = 1:numel(M.dTE)
    [A, M.TRdTE(q)] = basis(M.dTE(q), 'bssfp'); nb(q,:) = 1 ./ real(diag(inv(A'*A))).';
    A = basis(M.dTE(q), 'gre');                 ng(q,:) = 1 ./ real(diag(inv(A'*A))).';
    A = basis(M.dTE(q), 'classic');             nc(q,:) = 1 ./ real(diag(inv(A'*A))).';
end
M.nsa.bssfp = nb; M.nsa.gre = ng; M.nsa.classic = nc;
M.dTEmc = []; M.nsaMC = struct('bssfp', [], 'gre', []);
if P.nMC > 0
    M.dTEmc = linspace(M.dTE(1), M.dTE(end), 15).';
    M.nsaMC.bssfp = zeros(numel(M.dTEmc), nS); M.nsaMC.gre = M.nsaMC.bssfp;
    rng(0);
    for k = 1:numel(M.dTEmc)
        for mdl = {'bssfp', 'gre'}
            A = basis(M.dTEmc(k), mdl{1});
            rho = ones(nS, 1);
            n = (randn(Ne, P.nMC) + 1i*randn(Ne, P.nMC)) / sqrt(2);   % E|n|^2 = 1
            X = A \ (A*rho + n);
            M.nsaMC.(mdl{1})(k,:) = 1 ./ mean(abs(X - rho).^2, 2).';
        end
    end
end

% ---- NSA vs flip angle (scan dTE / TR, same reference as above) ----
M.flip = (5:2.5:120).';
M.ernst = acosd(exp(-P.TR ./ P.T1(:).'));
M.nsaFlip.bssfp = zeros(numel(M.flip), nS); M.nsaFlip.gre = M.nsaFlip.bssfp;
for q = 1:numel(M.flip)
    A = basis(dTE0, 'bssfp', M.flip(q)); M.nsaFlip.bssfp(q,:) = 1 ./ real(diag(inv(A'*A))).';
    A = basis(dTE0, 'greflip', M.flip(q)); M.nsaFlip.gre(q,:) = 1 ./ real(diag(inv(A'*A))).';
end
A = basis(dTE0, 'gre');     M.nsaFlip.greErnst = 1 ./ real(diag(inv(A'*A))).';
A = basis(dTE0, 'classic'); M.nsaFlip.classic  = 1 ./ real(diag(inv(A'*A))).';

    function [A, TR] = basis(d, mdl, fa)
        % echo times / TR for echo spacing d; data demodulated with the known B0
        % fa: flip angle [deg] for 'bssfp' / 'greflip' (default P.flip)
        if nargin < 3, fa = P.flip; end
        t  = TE(1) + (0:Ne-1)*d;
        TR = P.TR + (Ne-1)*(d - dTE0);
        A = zeros(Ne, nS);
        % common reference for all sequences / flips: at every echo the largest
        % bSSFP |Mxy| of any species anywhere on the profile at the selected flip
        if isequal(d, refD), ref = refV; else
            fr = linspace(-0.5, 0.5, 181).'/TR; ref = zeros(1, Ne);
            for jj = 1:nS, ref = max(ref, max(abs(bssfp_signal(t, fr, pp(jj, TR))), [], 1)); end
            ref = max(ref, eps); refD = d; refV = ref;
        end
        for jj = 1:nS
            E1 = exp(-TR/P.T1(jj));
            switch mdl
                case 'bssfp'
                    pq = pp(jj, TR); pq.alpha = fa;
                    s = bssfp_signal(t, M.dfs(jj) + P.b0, pq) .* exp(-1i*2*pi*P.b0*t);
                case 'classic'
                    % classic NSA: unit amplitude, no T1 / T2 / flip, no reference
                    A(:,jj) = exp(1i*2*pi*M.dfs(jj)*t).'; continue
                case 'greflip'
                    % spoiled GRE at flip fa: sin(a)(1-E1)/(1-cos(a)E1) * exp(-t/T2)
                    a = fa*pi/180;
                    s = sin(a)*(1-E1)/(1-cos(a)*E1) * exp(-t/P.T2(jj)) .* exp(1i*2*pi*M.dfs(jj)*t);
                otherwise
                    % spoiled GRE, each species at ITS Ernst angle acos(E1):
                    % signal per unit M0 = sqrt((1-E1)/(1+E1)) * exp(-t/T2)
                    s = sqrt((1-E1)/(1+E1)) * exp(-t/P.T2(jj)) .* exp(1i*2*pi*M.dfs(jj)*t);
            end
            A(:,jj) = (s ./ ref).';
        end
    end
end
