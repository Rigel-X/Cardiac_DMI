function [f] = fermi(N1, N2, cutoff, dim)
% -------------------------------------------------------------------------
% Fermi Filter Window
%
% Sample call: f = fermi(N,cutoff, beta, dim)
% N1 = length in longest dimension
% N2 = length in shortest dimension
% xres = pixel width along N1
% yres = pixel width along N2
% cutoff = fraction of N/2 in passband
% beta = severity of stopband; smaller beta, more severe
% the fall off. beta = 0.07813 * N/2 is GE default.
% dim = 1D returns fermi vector
% dim =2D returns fermi radial symmmetric matrix
%
% JHH 7/29/02 (modified from SBF 2-6-99)
% RO 3-1-08, abbrieviated for volumeviewer call
% if 1; (N1 >= N2);
x = -N1/2:N1/2;
if dim == 2    
    y = -N2/2:N2/2;
end
    %size(x)
% else
%     x = -N1/2 + 1 : N2/2;
%     x(find(x == 0)) = [];
% end
%y = x;
a = cutoff*max(x);
beta= 0.07813 * max(x);
if dim == 1 %1d filter
    r = sqrt(x.^2);
else
    [X,Y] = meshgrid(x,y);
    r = sqrt(X.^2 + Y.^2);
end
f = 1./(1+exp((r-a)./beta));
%f = resample(f,N2,N1);
end