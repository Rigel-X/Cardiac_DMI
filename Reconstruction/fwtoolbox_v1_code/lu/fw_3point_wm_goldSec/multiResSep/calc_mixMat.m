function A = calc_mixMat(TE, fieldStrength, mp)
%
% TE: a vector containing multiple echo times (for example: 3x1)
% fieldStrength: in Tesla
% mp: multiple-peak flag
%
% Example:
% TE =
% 
%     0.0016    0.0032    0.0048
% 
% >> A = calc_mixMat(TE, 1.5, 0)
% 
% A =
% 
%    1.0000            -0.5979 - 0.8016i
%    1.0000            -0.2850 + 0.9585i
%    1.0000             0.9387 - 0.3446i

TE = TE(:);
N = size(TE,1); % # of echoes

if nargin<2,
    fieldStrength = 3; 
end
if nargin<3,
    mp = 0;
end

% water-fat resonant frequency difference
if mp,
    
    df = [-420 -318 94]*fieldStrength/3;
    dfAmp = [0.75 0.17 0.08]; % amplitudes of multiple fat peaks
    c = zeros(N, 1);
    for k=1:N,
        c(k) = sum(exp(i*2*pi*df.*TE(k)).*dfAmp);
    end

else
    
    df = -420*fieldStrength/3; 
    c = exp(i*2*pi*df.*TE);
    
end

A = cat(2, ones(N, 1), c(:));
