function s = bssfp_signal(t, df, p)
% s = bssfp_signal(t, df, p)
% Multi-echo balanced SSFP signal (per unit M0) of one chemical species.
%
%   t   : echo times [s] measured from the RF centre, 1 x Ne
%   df  : off-resonance of this species relative to the RF carrier [Hz],
%         Nv x 1  (= chemical shift in Hz + local B0 offset)
%   p   : struct
%         .TR    [s]
%         .alpha flip angle [deg]
%         .T1, .T2 [s]
%         .sigma intravoxel B0 spread (Gaussian SD) [Hz], scalar or Nv x 1
%         .dphi  (optional) RF phase increment per TR [rad], default pi
%                (= the usual 0/180 alternation). LC-SSFP / phase-cycled
%                bSSFP: run with dphi = 0, pi/2, pi, 3*pi/2.
%         .nQuad (optional) number of Gauss-Hermite nodes, default 31
%   s   : Nv x Ne complex signal, in the data phase convention used by the
%         pipeline (phase = +2*pi*df*t, i.e. PrecessionIsClockwise = 1)
%
% Model (receiver phase follows the RF phase of the current TR):
%   one isochromat:  m(t) = m+(theta - dphi) * exp(+i*2*pi*df*t) * exp(-t/T2),
%                    theta = 2*pi*df*TR
%   m+(beta) is the steady state right after the RF pulse, for a spin that
%   precesses by beta per TR in the frame of the RF phase (Bloch matrix
%   solution).  RF phase increment dphi per TR = extra precession -dphi.
%   one voxel:       s(t) = E_delta[ m(t; df+delta) ],  delta ~ N(0, sigma^2)
%   Averaging over delta is what produces the "echo" at TR/2: in the pass
%   band m+ has a phase of about -beta/2, so the isochromats rephase at
%   t = TR/2 (signal rises towards TR/2, then decays again).
%
% Jie Xiang, Yale MRRC

t  = t(:).';
df = df(:);
if ~isfield(p,'nQuad') || isempty(p.nQuad), p.nQuad = 31; end
if ~isfield(p,'sigma') || isempty(p.sigma), p.sigma = 0; end
if ~isfield(p,'dphi')  || isempty(p.dphi),  p.dphi  = pi; end
sig = p.sigma(:);
if isscalar(sig), sig = repmat(sig, size(df)); end

tab = steadyStateTable(p.TR, p.alpha, p.T1, p.T2);

if all(sig == 0)
    x = 0; w = 1;
else
    [x, w] = gaussHermite(p.nQuad);
end

s = zeros(numel(df), numel(t));
for k = 1:numel(x)
    f  = df + sig * x(k);                              % Hz, Nv x 1
    mp = lookupTable(tab, 2*pi*f*p.TR - p.dphi);       % m+ for these isochromats
    s  = s + w(k) * (mp .* exp(1i*2*pi*f*t));          % free precession within TR
end
s = s .* exp(-t / p.T2);
end

% -------------------------------------------------------------------------
function tab = steadyStateTable(TR, alpha, T1, T2)
% m+(beta) on a fine periodic grid of beta = precession per TR in the RF
% frame.  Cached (several parameter sets) because it only depends on
% (TR, alpha, T1, T2).
persistent cache
if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
key = sprintf('%.9g_%.9g_%.9g_%.9g', TR, alpha, T1, T2);
if isKey(cache, key), tab = cache(key); return, end
if cache.Count > 5000, cache = containers.Map('KeyType','char','ValueType','any'); end
NG = 4096;
be = (0:NG-1).' * 2*pi/NG;
E1 = exp(-TR/T1); E2 = exp(-TR/T2); a = alpha*pi/180;
% steady state  M+ = Rx * ( E*Rz(beta)*M+ + [0;0;1-E1] )
%   ->  (I - Rx*E*Rz) M+ = Rx*[0;0;1-E1]
% closed form of the 3x3 solve, vectorised over beta
ca = cos(a); sa = sin(a); cb = cos(be); sb = sin(be);
b = [0; sa*(1-E1); ca*(1-E1)];                         % Rx*[0;0;1-E1]
% A = I - Rx*diag([E2 E2 E1])*Rz(beta), solved for all beta at once (Cramer)
a11 = 1 - E2*cb;     a12 = E2*sb;             a13 = zeros(NG,1);
a21 = -ca*E2*sb;     a22 = 1 - ca*E2*cb;      a23 = -sa*E1*ones(NG,1);
a31 = sa*E2*sb;      a32 = sa*E2*cb;          a33 = (1 - ca*E1)*ones(NG,1);
dA  = a11.*(a22.*a33 - a23.*a32) - a12.*(a21.*a33 - a23.*a31) + a13.*(a21.*a32 - a22.*a31);
Mx  = (b(1)*(a22.*a33 - a23.*a32) - a12.*(b(2)*a33 - a23*b(3)) + a13.*(b(2)*a32 - a22*b(3))) ./ dA;
My  = (a11.*(b(2)*a33 - a23*b(3)) - b(1)*(a21.*a33 - a23.*a31) + a13.*(a21*b(3) - b(2)*a31)) ./ dA;
tab = Mx + 1i*My;
cache(key) = tab;
end

function v = lookupTable(tab, beta)
NG = numel(tab);
u  = mod(beta, 2*pi) / (2*pi) * NG;                     % 0 .. NG
i0 = floor(u); fr = u - i0;
i0 = mod(i0, NG) + 1; i1 = mod(i0, NG) + 1;
v  = (1-fr) .* tab(i0) + fr .* tab(i1);
end

function [x, w] = gaussHermite(n)
% nodes/weights for E[f(X)], X ~ N(0,1)  (Golub-Welsch, probabilists' Hermite)
J = diag(sqrt(1:n-1), 1); J = J + J.';
[V, D] = eig(J);
[x, idx] = sort(diag(D));
w = V(1, idx).'.^2;
w = w / sum(w);
end
