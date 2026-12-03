function kspace_denoised = psd_denoise(kspace)

    [nRow, nCol] = size(kspace);
    
    Xf = fftshift(fft(kspace, [], 2),2);
    noise_band = Xf(:, end-6:end);
    N_PSD = mean(abs(noise_band).^2, 2);  % use last 10 elements for psd estimation
    
    f = linspace(-1, 1, nCol);  
    W = exp(-(f/0.5).^2); W = fftshift(W);          
    
    Xf_abs2 = abs(Xf).^2;
    PSD_denoised = zeros(size(Xf));
    for i = 1:nRow
        PSD_denoised(i,:) = max(Xf_abs2(i,:) - W .* N_PSD(i), 0);
    end
    
    % maintain the original phase
    Yf = sqrt(PSD_denoised) .* exp(1j * angle(Xf));
    Yf = ifftshift(Yf, 2);
    kspace_row_filtered = ifft(Yf, [], 2);
    
    % repeat for column
    Xf_col = fftshift(fft(kspace, [], 1),1);
    noise_band_col = Xf_col(end-6:end, :); 
    N_PSD_col = mean(abs(noise_band_col).^2, 1);
    
    f_col = linspace(-1, 1, nRow);
    W_col = exp(-(f_col/0.5).^2);
    W_col = fftshift(W_col);

    Xf_abs2_col = abs(Xf_col).^2;
    PSD_denoised_col = zeros(size(Xf_col));
    for j = 1:nCol
        PSD_denoised_col(:,j) = max(Xf_abs2_col(:,j) - W_col.' .* N_PSD_col(j), 0);
    end
    Yf_col = sqrt(PSD_denoised_col) .* exp(1j * angle(Xf_col));
    Yf_col = ifftshift(Yf_col, 1);
    kspace_col_filtered = ifft(Yf_col, [], 1);
    
    % average
    kspace_denoised = (kspace_row_filtered + kspace_col_filtered) / 2;
end