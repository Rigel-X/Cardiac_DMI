function img = make3DImages(rawdata, opts)
% make3DImages  3D multi-echo k-space -> complex images for IDEAL toolbox
%
%   img = make3DImages(rawdata)
%   img = make3DImages(rawdata, opts)
%
%   rawdata : [Nx, Ncoil, Ny, Nz, NTE]   (mapVBVD order: Col Cha Lin Par Eco,
%             averages already summed), e.g. 64 x 4 x 32 x 12 x 5
%   img     : [Nx, Ny, Nz, Ncoil, NTE]   single complex, ready for
%             data.images in fw_i2cm0c_3pluspoint_tsaojiang
%
%   opts (all optional):
%     .fermi    : 3D Fermi filter on/off            (default true)
%     .fermi1   : Fermi cutoff radius               (default 0.45)
%     .fermi2   : Fermi steepness                   (default 20)
%     .zfIP     : in-plane zero-fill factor (1,2,4) (default 1)
%     .zfZ      : through-plane zero-fill factor    (default 1)
%     .removeOS : remove 2x readout oversampling    (default false)
%     .forward  : true = forward FFT like your fft2c (default true)
%                 false = inverse FFT (image flipped relative to fft2c)

if nargin < 2, opts = struct; end
def = struct('fermi',true,'fermi1',0.45,'fermi2',20,'zfIP',1,'zfZ',1, ...
             'removeOS',false,'forward',true);
fn = fieldnames(def);
for i = 1:numel(fn)
    if ~isfield(opts,fn{i}), opts.(fn{i}) = def.(fn{i}); end
end

% ---- reorder to [Nx, Ny, Nz, Ncoil, NTE] ----
k = permute(rawdata, [1 3 4 2 5]);
[Nx, Ny, Nz, ~, ~] = size(k);

% ---- 3D Fermi filter (same definition as your 2D version) ----
if opts.fermi
    [jx, ky, kz] = ndgrid(1:Nx, 1:Ny, 1:Nz);
    r = sqrt((abs(jx-Nx/2)/Nx).^2 + (abs(ky-Ny/2)/Ny).^2 + (abs(kz-Nz/2)/Nz).^2);
    F = 1 ./ (1 + exp((r - opts.fermi1) * opts.fermi2));
    k = k .* F;                          % implicit expansion over coil & TE
end

% ---- centered zero-filling ----
newSz = [Nx*opts.zfIP, Ny*opts.zfIP, Nz*opts.zfZ];
if any(newSz ~= [Nx Ny Nz])
    sz = size(k); sz(end+1:5) = 1;
    kp = zeros([newSz, sz(4), sz(5)], 'like', k);
    o = floor((newSz - [Nx Ny Nz]) / 2);
    kp(o(1)+(1:Nx), o(2)+(1:Ny), o(3)+(1:Nz), :, :) = k;
    k = kp; clear kp
end

% ---- centered 3D FFT over x, y, z ----
img = k;
for d = 1:3
    img = ifftshift(img, d);
    if opts.forward
        img = fft(img, [], d);
    else
        img = ifft(img, [], d) * size(img, d);
    end
    img = fftshift(img, d);
end
img = img / sqrt(prod(newSz));

% ---- remove readout oversampling (crop central half in x) ----
if opts.removeOS
    nx = size(img,1);
    img = img(nx/4+1 : 3*nx/4, :, :, :, :);
end

img = single(img);
end
