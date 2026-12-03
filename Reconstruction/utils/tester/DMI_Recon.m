%%  Dixon reconstruction for X-Nuclei multi-echo SSFP
% Jie Xiang 12/10/2023, @Yale MRRC
% single shot, multiple averages

% Output: (1)TE images (2)B0 map in 2H Hz from gre_field_map and IDEAL
% (3)display carrier frequency and TR (4)Recon results w/ and w/o B0 correction
% (5) overlay the reconstructed DMI images with the structural images
% Also can you test, now that the TEs are correct, whether shifting the carrier freq ppmoff influences the recon some???(strange that it did not).

clear
close all
clc

% ---- data path read for data file reading ----
foldername = 'F:\CVData\DMI\20240731_DP_goodNatAbund\raw\';
addpath(genpath('F:\CVCoding\Dixon_messfp\Reconstruction\'))
% addpath(genpath('F:\CVCoding\SplitBregmanTVdenoising\SplitBregmanTVdenoising\'))

files=dir([foldername,'*.dat']);
addpath(foldername);

cutksp = 0;

gyro1H = 42.577478518;
gyro2H = 6.535902854;

%% ---- gre field map and display B0 ----
filenumber = 2; %16 in 20231010, 3 in HZ
measfile = files(filenumber).name;
twix1 = mapVBVD([foldername,measfile]) ;

% 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
% rawdata = twix.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = twix1{1,end}.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(sum(rawdata,11),6);
rawdata = sum(rawdata,7);%triggered
rawdata = squeeze(rawdata); % [Nx,coil,Ny,Te]
% rawdata = squeeze(sum(rawdata,4));
% use below in triggered field map
% rawdata = sum(rawdata,7);rawdata = sum(rawdata,4);rawdata = squeeze(rawdata);rawdata = squeeze(rawdata(:,:,:,6,:));

% rawdata = rawdata(65:192,:,33:96,:);
% rawdata = rawdata(49:80,:,25:40,:);
% rawdata = rawdata(33:96,:,17:48,:);
rawdata = rawdata(:,:,:,1:2);
[Nx,NoCoil,Ny,Nte] = size(rawdata);

if cutksp == 1
    for ntes = 1:Nte
        for ncoils = 1:NoCoil
            Ktemp1 = fftshift(fft(fftshift(squeeze(rawdata(:,ncoils,:,ntes))),[],1));
            Ktemp2 = Ktemp1(Nx/4+1:Nx*3/4,:);
            Ktemp3 = fftshift(ifft(fftshift(Ktemp2)));
            Ksamps(:,ncoils,:,ntes) = Ktemp3;
        end
    end
    rawdata = Ksamps;clear Ksamps
    [Nx,NoCoil,Ny,Nte] = size(rawdata);
end
rawdata(:,:,Ny+1:Nx/2,:)=0;Ny=Nx/2;

im = zeros(Nx,Ny,NoCoil);
fieldmap = zeros(Nx,Ny,NoCoil);
for nc = 1:size(rawdata,2)
    %     rawdata(:,nc,:,1)=imgaussfilt(real(squeeze(rawdata(:,nc,:,1))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,1))));
    %     rawdata(:,nc,:,2)=imgaussfilt(real(squeeze(rawdata(:,nc,:,2))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,2))));
    fieldmapraw = angle(fft2c(squeeze(rawdata(:,nc,:,2)))./fft2c(squeeze(rawdata(:,nc,:,1))));
    fieldmap(:,:,nc) = 1000000*((fieldmapraw))./(2*pi*(cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(2))-cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(1))));
    
    im(:,:,nc) = abs(fft2c(squeeze(rawdata(:,nc,:,1))));
    figure(1),
    subplot(1,4,1),imshow(abs(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
    subplot(1,4,2),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
    subplot(1,4,3),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,2)))),[])
    subplot(1,4,4),imshow(squeeze(fieldmap(:,:,nc)),[])
end

im = squeeze(sum(im.^2,3));

save('Ex1_fieldmap.mat','fieldmap','im')
% load('Ex1_fieldmap.mat')
fieldmap = squeeze(mean(fieldmap,3));
figure(2),subplot(1,4,1),imshow(fieldmap(Nx/4+1:3*Nx/4,:),[]),title('B0 1H in Hz'),colorbar

% roi = images.roi.AssistedFreehand;
% draw(roi)
% pmask = createMask(roi);
fieldmap = fieldmap.*(gyro2H/gyro1H);%.*pmask;
exoff = 0; fieldmap = fieldmap+exoff;

% fieldmap = imgaussfilt(fieldmap);
figure(2),subplot(1,4,2),imshow(fieldmap(Nx/4+1:3*Nx/4,:),[]),title('B0 2H in Hz'),colorbar
clc

fieldmap = imtranslate(fieldmap,[0, 0]);
% fieldmap = imresize(fieldmap,[128,64]);


%% ---- field map by IDEAL 3echo GRE ----
subsign = 1; % water-dmso or -(water-dmso)
ppmoff=4.8;%+8/18.92;%3.26;%ecarrier frequency water.
wa = 4.8; dmso = 1.3; %dmso2.5 fat1.3 acetate 1.8 glutamate2.3
gluc = 3.8;%metabolite ppm offset
reconlist = [3];
upsample = 0; % -1 down-sample, 1 upsample, 0 nothing
fermifilter = 1;% fermi filter

for rep = reconlist%[1,3:11]%length(files)
    % read data using mapVBVD
    measfile = files(rep).name;
    twix1 = mapVBVD([foldername,measfile]);
    if size(twix1,2)>1
    disp(['----- Center frequency = ',num2str(twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
    disp(['----- TR = ',num2str(twix1{1,end}.hdr.Protocol.lTR),' -----']) % NOT RIGHT
    else
    disp(['----- Center frequency = ',num2str(twix1.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
    disp(['----- TR = ',num2str(twix1.hdr.Protocol.lTR),' -----']) % NOT RIGHT
    end
    
    for i = 3:100, close(figure(i)),end
    % 11-D raw data: (Col) (Cha) (Lin) (Sli) Par (Ave) (Phs) (Eco) Rep Set (Seg)
    if size(twix1,2)>1
    rawdata = twix1{1,end}.image(:,1,:,:,1,:,:,:,1,1,:,1,1,1,1,1);
    else
        rawdata = twix1.image(:,1,:,:,1,:,:,:,1,1,:,1,1,1,1,1);
    end
    % rawdata = rawdata+twix2.image(:,1,:,:,1,501:1000,:,:,1,1,:,1,1,1,1,1)+twix2.image(:,1,:,:,1,1001:1500,:,:,1,1,:,1,1,1,1,1)+twix2.image(:,1,:,:,1,1501:2000,:,:,1,1,:,1,1,1,1,1);
    size(rawdata)
    rawdata = sum(rawdata,11); rawdata = squeeze(rawdata);
    
    [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
    if size(rawdata,5) == 1
        rawdata = permute(rawdata,[1,2,3,5,4]);
        rawdata = rawdata(:,:,:,:,:); %fewer averages find similar SNR
        [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
    end
    %
    if fermifilter == 1
        fermi1 = 0.45;	% Constants to control fermi filter
        fermi2 = 10; % if this is larger--fall off is steeper
        fermi = zeros(Nx, Ny);
        % Set up the fermi filter matrix
        % NOTE: This uses half the image dimensions.
        
        figure,subplot(1,5,1),imshow(fermi,[]);
        subplot(1,5,2),imshow(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
        subplot(1,5,3),imshow(abs(fft2c(squeeze(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
        
        for j=1:Nx
            for k=1:Ny
                rj =abs(j-Nx/2)/Nx;
                rk = abs(k-Ny/2)/Ny;
                r = sqrt(rj*rj + rk*rk);
                filt = 1.0 / ( 1.0 + exp((r-fermi1)*fermi2));
                fermi(j,k)= filt;
            end
        end
        for ntes = 1:NoEcho
            for nphases = 1:NoPhase
                for naverages = 1:NoAverage
                    rawdata(:,:,naverages,nphases,ntes)=rawdata(:,:,naverages,nphases,ntes).*fermi;%.*maskjie;
                end
            end
        end
        subplot(1,5,1),imshow(fermi,[]);
        subplot(1,5,4),imshow(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
        subplot(1,5,5),imshow(abs(fft2c(squeeze(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
    end
    
    if upsample == 1% zero fill, up-sample
        temp = zeros(2*Nx,2*Ny,NoAverage,NoPhase,NoEcho);
        temp(Nx/2+1:3*Nx/2,Ny/2+1:3*Ny/2,:,:, :) = rawdata;
        % temp = zeros(4*Nx,4*Ny,NoAverage,NoPhase,NoEcho);
        % temp(3*Nx/2+1:5*Nx/2,3*Ny/2+1:5*Ny/2,:,:, :) = rawdata;
        rawdata = temp; clear temp
    elseif upsample == -1
        % down-sample, match csi_fid
        rawdata = rawdata(17:48,9:24,:,:,:);
    end
    
    [Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);
    
    if cutksp == 1
        for ntes = 1:NoEcho
            for nphases = 1:NoPhase
                for naverages = 1:NoAverage
                    Ktemp1 = fftshift(fft(fftshift(squeeze(rawdata(:,:,naverages,nphases,ntes))),[],1));
                    Ktemp2 = Ktemp1(Nx/4+1:Nx*3/4,:);
                    Ktemp3 = fftshift(ifft(fftshift(Ktemp2)));
                    Ksamps(:,:,naverages,nphases,ntes) = Ktemp3;
                end
            end
        end
        rawdata = Ksamps; clear Ksamps
        [Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);
    end
    
    figure,imshow(abs(squeeze(sum(rawdata(:,:,:,1,1),3))),[])
    rawdata(:,Ny+1:Nx/2,:,:,:)=0;Ny=Nx/2;
    % downn-sampled, get rid of the last readout point
    % rawdata(96,:,:,:,:)=0*rawdata(96,:,:,:,:);
    % temp = rawdata;
    % temp = zeros(size(rawdata));
    % temp(49:80,25:40,:,:)=rawdata(49:80,25:40,:,:,:);
    % rawdata = temp;
    
    ImgRecon = zeros(NoAverage,NoEcho,NoPhase,Nx,Ny);
    for naves = 1:NoAverage
        for nechos = 1:NoEcho
            for nphases = 1:NoPhase
                ImgRecon(naves,nechos,nphases,:,:) = fft2c(squeeze(rawdata(:,:,naves,nphases,nechos)));
            end
        end
    end
    
    % ImgRecon = squeeze(sum(ImgRecon,3));% add phases together
    
    ImgRecon = squeeze(sum(ImgRecon,1));
    if size(ImgRecon,4) == 1
        ImgRecon = permute(ImgRecon,[1,4,2,3]); % -> [Te, phase, Nx, Ny]
    end
    
    NoPhase = size(ImgRecon,2);
    
    % ImgRecon = sum(ImgRecon,2);% add phases together
    
    removeStm = 1;
    if removeStm == 1
        figure,imshow(squeeze(abs(ImgRecon(1,1,:,:))),[]),title('draw ROI that needs to be removed')
        roi = images.roi.AssistedFreehand; draw(roi)
        maskn = createMask(roi);
        maskn = 1-maskn;
        for i = 1:NoEcho, ImgRecon(i,1,:,:)=squeeze(ImgRecon(i,1,:,:)).*maskn; end
    end
    
    
    ImgAll = ImgRecon;
    NTEu=NoEcho; %number of TEs to use.
    if size(twix1,2)>1
    TEs = cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(1:NoEcho));
    else
        TEs = cell2mat(twix1.hdr.MeasYaps.alTE(1:NoEcho));
    end
    TEsu=TEs(1:NTEu);
    
    % x=squeeze(abs(ImgAll(1,1,:,:)));x1=x.*masks;x2=x.*maskn;
    % SNR = mean(mean(x1(:)))/std(x2(:))
    
    % field map phase correction
    % for fieldcor = 0:0
    
    % figure(3),imshow(abs(squeeze(ImgAll(1,1,:,:))),[])
    %
    for nphases = 1:NoPhase
        
        ImgRecon = permute(squeeze(ImgAll(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
        
        
        % --- Dixon fat water ---
        %https://www.ismrm.org/workshops/FatWater12/data.htm water fat toolbox...
        [Nxx,Nyy,Nzz,NoCoil,NoEcho]=size(ImgRecon);
        
        midte=floor(NoEcho/2)+1;
        mask=ones(Nxx,Nyy);
        
        load('F:\CVCoding\Dixon_messfp\Reconstruction\mydata1.mat')%load data
        data.TE=[];data.images=[];
        % data.TE = (TEsu-TEsu(midte))*.001;
        data.TE = (TEsu)*.000001;
        
        figure(3),
        for te=1:NTEu
            data.images(:,:,1,1,te)=squeeze(ImgRecon(:,:,1,1,te)).*mask;
            subplot(2,NTEu,te); imagesc(abs(data.images(:,:,1,1,te))),title(['TE = ',num2str(TEsu(te)/1000),'ms']);
            subplot(2,NTEu,NTEu+te); imagesc(angle(data.images(:,:,1,1,te)));axis equal;axis off;
        end
        
        yy=data.images;
        data.images=single(yy);
        data.FieldStrength=3; %this is for proton
        % data.FieldStrength=2.333*(3/15.2) % this is for deuterium
        data.FieldStrength = data.FieldStrength*6.536/42.577; % ratio of 2H and 1H
        
        %2.34;%1.5T=63MHz-->98MHz=2.3333T
        %------------------------------------------------------
        data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
        %-----------------------------------------------------
        %delete('mydata.mat');
        cd(foldername);
        mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_phase',nphases,'.mat');
        save(mydataname, 'data');
        clear algoParams;
        
        if (0)
            outParams=testHierarchicalIDEAL;
        else
            
            % + -
            algoParams.species(1).name = 'water';
            algoParams.species(1).frequency =subsign*(wa-ppmoff);
            algoParams.species(1).relAmps = 1;
            algoParams.species(2).name = 'dmso';
            algoParams.species(2).frequency =subsign*(dmso-ppmoff);
            % algoParams.species(2).name = 'dmso';
            % algoParams.species(2).frequency =subsign*(dmso-ppmoff);
            algoParams.species(2).relAmps = 1;
            
            algoParams.AssumeSinglePeakAsWater=0;%turn on when needed..
            
            [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);
            if algoParams.AssumeSinglePeakAsWater==1
                outParams.species(2).amps=0*outParams.species(2).amps;
                magimage=0*outParams.species(3).amps;
                for te=1:NoEcho
                    magimage=magimage+imageTE(:,:,te).*conj(imageTE(:,:,te));
                end
                magimage=sqrt(magimage);
                outParams.species(1).amps=magimage;
            end
        end
        
        nspecies=2;
        
        for i=1: nspecies
            outParams.species(i).amps=(outParams.species(i).amps);
            maxi(i)=max(max( abs(outParams.species(i).amps)));
        end
        maxo=max(maxi);
        outParams.fiterror=(outParams.fiterror);
        
        
        
        close(figure(4)),figure(4),
        
        
        for i = 1:nspecies
            outParams.species(i).amps = outParams.species(i).amps.*100000;
        end
        img1 = (abs(outParams.species(1).amps));
        img2 = (abs(outParams.species(2).amps));
        
        maxint = max(max(img1(:)),max(img2(:)));
        subplot(1,4,1); imagesc(img1(Nx/4+1:3*Nx/4,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); %caxis([0,maxint]);%caxis([0,.7*maxo]);
        % subplot(1,4,1); imagesc(img1(:,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
        
        subplot(1,4,2);imagesc(img2(Nx/4+1:3*Nx/4,:));
        % subplot(1,4,2);imagesc(img2(:,:));
        
        axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));%caxis([0,maxint]);%caxis([0,.7*maxo]);
        subplot(1,4,3);
        
        axis equal; axis off;%caxis([0,maxint]);%caxis([0,.7*maxo]);
        pause(3)
        
        figure,imagesc(cat(2,img1(Nx/4+10:3*Nx/4,:),img2(Nx/4+10:3*Nx/4,:))),axis equal,axis tight,axis off
        
        if size(twix1,2)>1
        fieldmap = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(2))-cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(1))));
        else
        fieldmap = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix1.hdr.MeasYaps.alTE(2))-cell2mat(twix1.hdr.MeasYaps.alTE(1))));
        end
        
        fieldmap = fieldmap.*(gyro2H/gyro1H);%.*pmask;
        exoff = 0; fieldmap = fieldmap+exoff;
        
        % fieldmap = imgaussfilt(fieldmap);
        figure(2),subplot(1,4,2),imshow(fieldmap(Nx/4+1:3*Nx/4,:),[]),title('B0 2H in Hz'),colorbar
        clc
        
        fieldmap = imtranslate(fieldmap,[0, 0]);
        
        % stophere
        
        save(mydataname,'algoParams', 'outParams','-append');
        
    end
    
    % end
    % end
end

%% ---- reconstruct selected MESSFP data ----
subsign = 1; % water-dmso or -(water-dmso)
ppmoff=4.8;%+8/18.92;%3.26;%ecarrier frequency water.
wa = 4.8; dmso = 1.3; %dmso2.5 fat1.3 acetate 1.8 glutamate2.3
gluc = 3.8;%metabolite ppm offset
lac=1.3; % not used
use3=1; % 0 only two metabolites
fieldcor = 1; % B0 map correction
% reconlist = [1,3:9,15:22];
reconlist = [3];
upsample = 1; % -1 down-sample, 1 upsample, 0 nothing
fermifilter = 1;% fermi filter
UnifAve = 1;
psddenoise = 1; % psd denoise, estimated noise subtracted from spectral
tvdenoise = 0; mu = 1; % total variation denoise

for rep = reconlist%[1,3:11]%length(files)
    % read data using mapVBVD
    measfile = files(rep).name;
    twix2 = mapVBVD([foldername,measfile]);
    disp(['----- Center frequency = ',num2str(twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
    disp(['----- TR = ',num2str(twix2.hdr.Protocol.lTR),' -----']) % NOT RIGHT
    
    if fieldcor == 1
        fieldmapfinal = fieldmap + twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency.*(gyro2H/gyro1H)-twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
        % fieldmapfinal = double(ones(size(fieldmap))).*twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency.*(gyro2H/gyro1H)-twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
        figure(2),subplot(1,4,2),imshow(fieldmapfinal(Nx/4+1:3*Nx/4,:),[]),title('B0 2H in Hz color bar wrong?'),colorbar
        % fieldmapfinal = fieldmap;
    end
    
    for i = 3:100, close(figure(i)),end
    % 11-D raw data: (Col) (Cha) (Lin) (Sli) Par (Ave) (Phs) (Eco) Rep Set (Seg)
    rawdata = twix2.image(:,1,:,:,1,:,:,:,1,1,:,1,1,1,1,1);
%     rawdata = twix2.image(:,1,:,:,1,1:50,:,:,1,1,:,1,1,1,1,1);
%     rawdata = rawdata+twix2.image(:,1,:,:,1,501:1000,:,:,1,1,:,1,1,1,1,1)+twix2.image(:,1,:,:,1,1001:1500,:,:,1,1,:,1,1,1,1,1)+twix2.image(:,1,:,:,1,1501:2000,:,:,1,1,:,1,1,1,1,1);
    size(rawdata)
    
%     if UnifAve == 0
%         rawdata = cat(6,rawdata(:,:,:,:,:,:,:,:,:,:,1:end/2),rawdata(:,:,:,:,:,:,:,:,:,:,end/2+1:end));
%         tmp = cat(6,rawdata(:,:,:,:,:,:,:,:,:,:,1:end/2),rawdata(:,:,:,:,:,:,:,:,:,:,1:end/2));
%         tmp(:,:,:,:,:,1:2:end,:,:,:,:,:) = rawdata(:,:,:,:,:,:,:,:,:,:,1:end/2);
%         tmp(:,:,:,:,:,2:2:end,:,:,:,:,:) = rawdata(:,:,:,:,:,:,:,:,:,:,end/2+1:end);
%         rawdata = tmp; clear tmp
%     end   
    nonZeroMask = rawdata ~= 0; sumA = sum(sum(nonZeroMask, 6),11);
    figure(37),plot(squeeze(sumA(1,1,:,1,1,1,1,1)))
    
    rawdata = sum(rawdata,11); rawdata = squeeze(rawdata);
    [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
    
    if size(rawdata,5) == 1
        rawdata = permute(rawdata,[1,2,3,5,4]);
        rawdata = rawdata(:,:,:,:,:); %fewer averages find similar SNR
        [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
    end
    
    %
    isECGbin = 0;    
    if isECGbin == 1
        data_reshaped = permute(rawdata, [1, 5, 4, 3, 2]);  % [64, 5, 1, 540, 32]
        data_reshaped = reshape(data_reshaped, Nx, []);
        load('binecg_for2D_DMI.mat', 'binecg')
        binecg(binecg<5)=0;binecg(binecg>=5 & binecg<=10)=1;data_reshaped = data_reshaped.*binecg;
        rawdata = reshape(data_reshaped, Nx, NoEcho, NoPhase, NoAverage, Ny);  % [x, echo, average, y]
        rawdata = permute(rawdata, [1, 5, 4, 3, 2]);    % ? [64, 32, 540, 5]
    end
    
%     % weighted average
%     nonZeroMask = rawdata ~= 0; 
%     sumA = sum(rawdata, 3);  
%     countA = sum(nonZeroMask, 3);
%     countA(countA == 0) = 1;  
%     avgA = sumA ./ countA; 
%     avgA(countA == 1 & sumA == 0) = 0;
%     rawdata = avgA;
%     figure,subplot(2,2,1),imshow(squeeze(abs(sumA(:,:,1,1,1))),[]),subplot(2,2,2),imshow(abs(fft2c(squeeze(sumA(:,:,1,1,1)))),[])
%     subplot(2,2,3),imshow(squeeze(abs(avgA(:,:,1,1,1))),[]),subplot(2,2,4),imshow(abs(fft2c(squeeze(avgA(:,:,1,1,1)))),[])
%     NoAverage = 1;
    
    
    if fermifilter == 1
        fermi1 = 0.45;	% Constants to control fermi filter
        fermi2 = 20; % if this is larger--fall off is steeper
        fermi = zeros(Nx, Ny);
        % Set up the fermi filter matrix
        % NOTE: This uses half the image dimensions.
        
        figure,subplot(1,5,1),imshow(fermi,[]);
        subplot(1,5,2),imshow(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
        subplot(1,5,3),imshow(abs(fft2c(squeeze(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
        
        for j=1:Nx
            for k=1:Ny
                rj =abs(j-Nx/2)/Nx;
                rk = abs(k-Ny/2)/Ny;
                r = sqrt(rj*rj + rk*rk);
                filt = 1.0 / ( 1.0 + exp((r-fermi1)*fermi2));
                fermi(j,k)= filt;
            end
        end
        for ntes = 1:NoEcho
            for nphases = 1:NoPhase
                for naverages = 1:NoAverage
                    rawdata(:,:,naverages,nphases,ntes)=rawdata(:,:,naverages,nphases,ntes).*fermi;%.*maskjie;
                end
            end
        end
        subplot(1,5,1),imshow(fermi,[]);
        subplot(1,5,4),imshow(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
        subplot(1,5,5),imshow(abs(fft2c(squeeze(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
    end
    
    if upsample == 1% zero fill, up-sample
        temp = zeros(2*Nx,2*Ny,NoAverage,NoPhase,NoEcho);
        temp(Nx/2+1:3*Nx/2,Ny/2+1:3*Ny/2,:,:, :) = rawdata;
        % temp = zeros(4*Nx,4*Ny,NoAverage,NoPhase,NoEcho);
        % temp(3*Nx/2+1:5*Nx/2,3*Ny/2+1:5*Ny/2,:,:, :) = rawdata;
        rawdata = temp; clear temp
    elseif upsample == -1
        % down-sample, match csi_fid
        rawdata = rawdata(17:48,9:24,:,:,:);
    end
    
    [Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);
    
    if cutksp == 1
        for ntes = 1:NoEcho
            for nphases = 1:NoPhase
                for naverages = 1:NoAverage
                    Ktemp1 = fftshift(fft(fftshift(squeeze(rawdata(:,:,naverages,nphases,ntes))),[],1));
                    Ktemp2 = Ktemp1(Nx/4+1:Nx*3/4,:);
                    Ktemp3 = fftshift(ifft(fftshift(Ktemp2)));
                    Ksamps(:,:,naverages,nphases,ntes) = Ktemp3;
                end
            end
        end
        rawdata = Ksamps; clear Ksamps
        [Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);
    end
    
    figure,imshow(abs(squeeze(sum(rawdata(:,:,:,1,1),3))),[])
     
    % downn-sampled, get rid of the last readout point
    % rawdata(96,:,:,:,:)=0*rawdata(96,:,:,:,:);
    % temp = rawdata;
    % temp = zeros(size(rawdata));
    % temp(49:80,25:40,:,:)=rawdata(49:80,25:40,:,:,:);
    % rawdata = temp;
    
    ImgRecon = zeros(NoAverage,NoEcho,NoPhase,Nx,Ny);
    for naves = 1:NoAverage
        for nechos = 1:NoEcho
            for nphases = 1:NoPhase
                tmp = squeeze(rawdata(:,:,naves,nphases,nechos));
                ImgRecon(naves,nechos,nphases,:,:) = fft2c(tmp);
            end
        end
    end
    
    % ImgRecon = squeeze(sum(ImgRecon,3));% add phases together
    
    ImgRecon = squeeze(sum(ImgRecon,1));
    if size(ImgRecon,4) == 1
        ImgRecon = permute(ImgRecon,[1,4,2,3]); % -> [Te, phase, Nx, Ny]
    end
    
    if psddenoise == 1
        for nechos = 1:NoEcho
            for nphases = 1:NoPhase
                ImgRecon_ksp = ifft2c(squeeze(ImgRecon(nechos,nphases,:,:)));
                ImgRecon(nechos,nphases,:,:) = fft2c(psd_denoise(ImgRecon_ksp));
            end
        end
    end
    if tvdenoise == 1
        for nechos = 1:NoEcho
            for nphases = 1:NoPhase
                ImgRecon_org = squeeze(ImgRecon(nechos,nphases,end/4+1:3*end/4,:));
                g_denoise_tv = SB_ATV(100000*ImgRecon_org(:),mu);% SB_ITV or SB_ATV functions
%                 g_denoise_tv = SB_ATV(real(100000*ImgRecon_org(:)),mu)+1i*SB_ATV(imag(100000*ImgRecon_org(:)),mu); 
                ImgRecon(nechos,nphases,end/4+1:3*end/4,:) = reshape(g_denoise_tv,size(ImgRecon_org))/100000;
            end
        end
    end
    
    
    NoPhase = size(ImgRecon,2);
    
    % ImgRecon = sum(ImgRecon,2);% add phases together
    
    removeStm = 0;
    if removeStm == 1
        figure,imshow(squeeze(abs(ImgRecon(1,1,:,:))),[])
        roi = images.roi.AssistedFreehand; draw(roi)
        maskn = createMask(roi);
%         load('heartMask.mat', 'maskn')
%         maskn = 1-maskn;
        for i = 1:NoEcho, ImgRecon(i,1,:,:)=squeeze(ImgRecon(i,1,:,:)).*maskn; end
    end
    
    
    ImgAll = ImgRecon;
    NTEu=NoEcho; %number of TEs to use.
    TEs = cell2mat(twix2.hdr.MeasYaps.alTE(1:NoEcho));
    TEsu=TEs(1:NTEu);
    
    % x=squeeze(abs(ImgAll(1,1,:,:)));x1=x.*masks;x2=x.*maskn;
    % SNR = mean(mean(x1(:)))/std(x2(:))
    
    % field map phase correction
    % for fieldcor = 0:0
    
    % figure(3),imshow(abs(squeeze(ImgAll(1,1,:,:))),[])
    if fieldcor == 1
        ImgAll2 = ImgAll;
        fieldmapfinal = imresize(fieldmapfinal,[size(ImgAll,3),size(ImgAll,4)]);
        for nechos = 1:NoEcho
            ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*fieldmapfinal*TEsu(nechos)/1000000);
        end
    end
    %
    for nphases = 1:NoPhase
        if fieldcor == 1
            disp('----- w/ field map correction -----')
            ImgRecon = permute(squeeze(ImgAll2(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
        else
            disp('----- w/o field map correction -----')
            ImgRecon = permute(squeeze(ImgAll(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
        end
        
        % --- Dixon fat water ---
        %https://www.ismrm.org/workshops/FatWater12/data.htm water fat toolbox...
        [Nxx,Nyy,Nzz,NoCoil,NoEcho]=size(ImgRecon);
        
        midte=floor(NoEcho/2)+1;
        mask=ones(Nxx,Nyy);
        
        load('F:\CVCoding\Dixon_messfp\Reconstruction\mydata1.mat')%load data
        data.TE=[];data.images=[];
        % data.TE = (TEsu-TEsu(midte))*.001;
        data.TE = (TEsu)*.000001;
        
        figure(3),
        if fieldcor == 1, figure(5), end
        for te=1:NTEu
            data.images(:,:,1,1,te)=squeeze(ImgRecon(:,:,1,1,te)).*mask;
            subplot(2,NTEu,te); imagesc(abs(data.images(:,:,1,1,te))),title(['TE = ',num2str(TEsu(te)/1000),'ms']);
            subplot(2,NTEu,NTEu+te); imagesc(angle(data.images(:,:,1,1,te)));axis equal;axis off;
        end
        
        
        data.images=single(ImgRecon);
        data.FieldStrength=3; %this is for proton
        % data.FieldStrength=2.333*(3/15.2) % this is for deuterium
        data.FieldStrength = data.FieldStrength*6.536/42.577; % ratio of 2H and 1H
        
        %2.34;%1.5T=63MHz-->98MHz=2.3333T
        %------------------------------------------------------
        data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
        %-----------------------------------------------------
        %delete('mydata.mat');
        cd(foldername);
        mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_phase',nphases,'.mat');
        save(mydataname, 'data');
        clear algoParams;
        
        if (0)
            outParams=testHierarchicalIDEAL;
        else
            
            % + -
            algoParams.species(1).name = 'water';
            algoParams.species(1).frequency =subsign*(wa-ppmoff);
            algoParams.species(1).relAmps = 1;
            algoParams.species(2).name = 'dmso';
            algoParams.species(2).frequency =subsign*(dmso-ppmoff);
            % algoParams.species(2).name = 'dmso';
            % algoParams.species(2).frequency =subsign*(dmso-ppmoff);
            algoParams.species(2).relAmps = 1;
            if use3==1
                algoParams.species(3).name = 'gluc';
                algoParams.species(3).relAmps = 1;
                algoParams.species(3).frequency= subsign*(gluc-ppmoff);
            end
            algoParams.AssumeSinglePeakAsWater=0;%turn on when needed..
            
            [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);
            if algoParams.AssumeSinglePeakAsWater==1
                outParams.species(2).amps=0*outParams.species(2).amps;
                if use3==1
                    outParams.species(3).amps=0*outParams.species(3).amps;
                end
                magimage=0*outParams.species(3).amps;
                for te=1:NoEcho
                    magimage=magimage+imageTE(:,:,te).*conj(imageTE(:,:,te));
                end
                magimage=sqrt(magimage);
                outParams.species(1).amps=magimage;
            end
        end
        
        nspecies=2;
        if use3==1
            nspecies=3;
        end
        for i=1: nspecies
            outParams.species(i).amps=(outParams.species(i).amps);
            maxi(i)=max( abs(outParams.species(i).amps(:)));
        end
        maxo=max(maxi);
        outParams.fiterror=(outParams.fiterror);
        if use3==0 % a placeholder.
            outParams.species(3).amps=0*outParams.species(2).amps;
        end
        
        if fieldcor == 1
            close(figure(6)),figure(6),
        else
            close(figure(4)),figure(4),
        end
        
        for i = 1:3
            outParams.species(i).amps = outParams.species(i).amps.*100000;
        end
        
        %
        % img1 = imgaussfilt(abs(outParams.species(1).amps));
        % img2 = imgaussfilt(abs(outParams.species(2).amps));
        % img3 = imgaussfilt(abs(outParams.species(3).amps));
        img1 = (abs(outParams.species(1).amps));
        img2 = (abs(outParams.species(2).amps));
        if use3==1
            img3 = (abs(outParams.species(3).amps));
        end
        %
        % imgdenoise = 1;
        % if imgdenoise == 1
        % net = denoisingNetwork('DnCNN');
        % img1 = denoiseImage(img1,net);
        % img2 = denoiseImage(img2,net);
        % img3 = denoiseImage(img3,net);
        % end
        
        % x=squeeze(abs(img1));x1=x.*masks;x2=x.*maskn;
        % SNR = 1.5*mean(mean(x1(:)))/std(x2(:))
        %
        % x=squeeze(abs(img2));x1=x.*masks;x2=x.*maskn;
        % SNR = 1.5*mean(mean(x1(:)))/std(x2(:))
        %
        % x=squeeze(abs(img3));x1=x.*masks;x2=x.*maskn;
        % SNR = 1.5*mean(mean(x1(:)))/std(x2(:))
        
        maxint = max(max(img1(:)),max(img2(:)));
        if use3==1, maxint = max([max(img1(:)),max(img2(:)),max(img3(:))]);end
        subplot(1,4,1); imagesc(img1(Nx/4+1:3*Nx/4,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); %caxis([0,maxint]);%caxis([0,.7*maxo]);
        % subplot(1,4,1); imagesc(img1(:,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
        
        subplot(1,4,2);imagesc(img2(Nx/4+1:3*Nx/4,:));
        % subplot(1,4,2);imagesc(img2(:,:));
        
        axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));%caxis([0,maxint]);%caxis([0,.7*maxo]);
        subplot(1,4,3);
        if use3==1
            imagesc(img3(Nx/4+1:3*Nx/4,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
            %     imagesc(img3(:,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
        end
        axis equal; axis off;%caxis([0,maxint]);%caxis([0,.7*maxo]);
        % subplot(1,4,4);imagesc(abs(outParams.fiterror));caxis([0,.7*maxo]);axis equal; axis off;title('fit error');
        % outParams.species
        pause(3)
        
        if use3==1
            figure,imagesc(cat(2,img1(Nx/4+10:3*Nx/4,:),img2(Nx/4+10:3*Nx/4,:),img3(Nx/4+10:3*Nx/4,:))),axis equal,axis tight,axis off
        else
            figure,imagesc(cat(2,img1(Nx/4+10:3*Nx/4,:),img2(Nx/4+10:3*Nx/4,:))),axis equal,axis tight,axis off
        end
        fieldmap2 = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix2.hdr.MeasYaps.alTE(2))-cell2mat(twix2.hdr.MeasYaps.alTE(1))));
        
        if fieldcor == 1
            figure(2),subplot(1,4,4),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz after correction'),colorbar
        else
            figure(2),subplot(1,4,3),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz'),colorbar
        end
        
        % stophere
        
        save(mydataname,'algoParams', 'outParams','-append');
        
        EstImg = [];MapDiff=[];
        for ne = 1:5
            ppm2hz = twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency/1000000;
            iwat = abs(outParams.species(1).amps).*exp(-1i*2*pi*ppm2hz*(wa-ppmoff)*TEsu(ne)/1000000);
            idmso = abs(outParams.species(2).amps).*exp(-1i*2*pi*ppm2hz*(dmso-ppmoff)*TEsu(ne)/1000000);
            igluc = abs(outParams.species(3).amps).*exp(-1i*2*pi*ppm2hz*(gluc-ppmoff)*TEsu(ne)/1000000);
            EstImg(:,:,ne) = abs(iwat+idmso+igluc);
            MapDiff(:,:,ne) = abs(100000*abs(squeeze(data.images(:,:,1,1,ne)))-abs(iwat+idmso+igluc));
        end
        figure,subplot(1,3,1),imshow(100000*abs(squeeze(data.images(end/4+1:end/4*3,:,1,1,1))),[]), title('original image'),colorbar
        subplot(1,3,2),imshow(EstImg(end/4+1:end/4*3,:,ne),[0,max(max(100000*abs(squeeze(data.images(end/4+1:end/4*3,:,1,1,1)))))]),title('estimated image'),colorbar
        MapDiff = sqrt(sum(MapDiff.^2,3)/5);
        subplot(1,3,3),imshow(MapDiff(end/4+1:end/4*3,:)./sqrt(sum(squeeze(EstImg(end/4+1:end/4*3,:,:)).^2,3)),[]),title('relative RMSE'),colorbar
        subplot(1,3,3),imshow(MapDiff(end/4+1:end/4*3,:),[0,0.3*max(max(100000*abs(squeeze(data.images(end/4+1:end/4*3,:,1,1,1)))))]),title('RMSE'),colorbar

    end
    
    % end
    % end
end

%% ---- GRE structural images ----
reconMyselfgre = 0;
if reconMyselfgre == 1
    filenumber = 8;
    measfile = files(filenumber).name;
    twix2 = mapVBVD([foldername,measfile]) ;
    % 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
    rawdata = twix2{1,end}.image(:,:,:,1,1,1,1,1,1,1,:,1,1,1,1,1); size(rawdata)
    rawdata = squeeze(rawdata); % [Nx,coil,Ny]
    [Nx, NoCoil, Ny] = size(rawdata); im  = zeros(Nx,Ny,NoCoil);
    for nc = 1:NoCoil
        im (:,:,nc) = fft2c(squeeze(rawdata(:,nc,:)));
    end
    im = squeeze(sqrt(sum(abs(im).^2,3)));
    figure,imshow(abs(im),[])
    save('Img_Structure.mat','im')
else% ---- read from dicom ----
    im = dicomread('F:\CVData\DMI\20250624_DP_glucose_wbaseLine\dcm\11260000\88952902');
    im = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40791053');
    im = dicomread('F:\CVData\DMI\20250114_LB\dcm\14280001\57885874');
    im = dicomread('F:\CVData\DMI\20250428_KR\dcm\_20250428_152649.100000_13\2D_trufi_1H_3AVE_FOV500_trig_47001_MR\26.dcm');
    % figure,imshow(rot90(im,3),[]);
    % im=rot90(im,3);
    im = flipud(im);
    im = cat(1,zeros(128,256),im,zeros(128,256));
    im = cat(2,zeros(192,24),im,zeros(192,24));
    figure,imshow(im,[]);
end
%% overlay images simplified
im = dicomread('F:\CVData\DMI\20260312_pig\dcm-sorted\PIG_0310-GG\20XXXXXX-0011\SE0036 ANA1H_SSFP_FOV500\OUTIM0001.dcm');
load('mydata_3_0_phase1.mat', 'outParams')
A = double(im); % background image
specn = 2;
is2leg = 1; % 1 = scale across 2 legs, 0 = on this leg only
B = abs(outParams.species(specn).amps(end/4+1:3*end/4,:));
focusroi = 0; % show ROI only
scaleint = 1; % show different species within the same scale

[xa,ya]=size(A); [xb,yb]=size(B); 
B = rot90(B,3); B = imresize(B,[xa,ya]);
figure(specn),subplot(1,3,1),imshow(A,[])
subplot(1,3,2),imshow(B,[])

A=A-min(A(:)); A=A./max(A(:));A=repmat(A,[1,1,3]);

if focusroi == 1
    figure(4),imshow(abs(B),[])
    roi = images.roi.AssistedFreehand; draw(roi),title('choose ROI for analysis')
    maskn = createMask(roi);
    B = B.*maskn;
end

if is2leg == 1
    load('mydata_3_0_phase1.mat', 'outParams')
    for i = 1:size(outParams.species,2)
        temp(i) = max(max(abs(outParams.species(i).amps(end/4+1:3*end/4,:))));
    end
    maxint_i1 = max(temp(:));
    load('mydata_5_0_phase1.mat', 'outParams')
    for i = 1:size(outParams.species,2)
        temp(i) = max(max(abs(outParams.species(i).amps(end/4+1:3*end/4,:))));
    end
    maxint_i = max(maxint_i1,max(temp(:)));
else
    for i = 1:size(outParams.species,2)
        temp(i) = max(max(abs(outParams.species(i).amps(end/4+1:3*end/4,:))));
    end
    maxint_i = max(temp(:));
end
maxint = 0.8*maxint_i;

figure(specn),subplot(1,3,3),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
    h = imshow(B(:,:)/ maxint,[0,1]);
    adata = B(:,:)/maxint;
else
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;



%% overlay images
% figure,imshow(cat(2,abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1))),abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:))),[])
% close all
isusecine = 1;
% if isusecine == 1
%     load('im_axial.mat', 'im')
% end

B = 0.7*100000*squeeze(abs(data.images(:,:,1,1,1)));
if upsample == 0
    B = imresize(B,2);
elseif upsample == -1
    B = imresize(B,4);
end
if isusecine == 1
    B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end

focusroi = 0;
if focusroi == 1
    figure,imshow(abs(B),[])
    roi = images.roi.AssistedFreehand; draw(roi),title('choose ROI for analysis')
    maskn = createMask(roi);
    B = B.*maskn;
end

scaleint = 1;
temp = [abs(outParams.species(1).amps(end/4+1:3*end/4,:)),abs(outParams.species(2).amps(end/4+1:3*end/4,:)),abs(outParams.species(3).amps(end/4+1:3*end/4,:))];
if focusroi == 1
    temp = [imresize(maskn(end/4+1:3*end/4,:),size(outParams.species(1).amps(end/4+1:3*end/4,:))).*abs(outParams.species(1).amps(end/4+1:3*end/4,:)),imresize(maskn(end/4+1:3*end/4,:),size(outParams.species(1).amps(end/4+1:3*end/4,:))).*abs(outParams.species(2).amps(end/4+1:3*end/4,:)),imresize(maskn(end/4+1:3*end/4,:),size(outParams.species(1).amps(end/4+1:3*end/4,:))).*abs(outParams.species(3).amps(end/4+1:3*end/4,:))];
end
maxint_i = max(temp(:));
maxint = 0.8*maxint_i;

A = zeros(size(B));A=double(im);%A(33:96,:)=im;
A = imresize(A,size(B));

% for ii = 1:3; Ball(:,:,ii) = abs(outParams.species(ii).amps);end
A=A-min(A(:)); A=A./max(A(:));
A=repmat(A,[1,1,3]);

figure(22),subplot(2,3,4),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
    h = imshow(B(:,:)/ maxint,[0,1]);
    adata = B(:,:)/maxint;
else
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;
title('raw image')


B = 0.7*squeeze(EstImg(:,:,1));
if upsample == 0
    B = imresize(B,2);
elseif upsample == -1
    B = imresize(B,4);
end
if isusecine == 1
    B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end
if focusroi == 1
    figure,imshow(abs(B),[])
    roi = images.roi.AssistedFreehand; draw(roi),title('choose ROI for analysis')
    maskn = createMask(roi);
    B = B.*maskn;
end

figure(22),subplot(2,3,5),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
    h = imshow(B(:,:)/ maxint,[0,1]);
    adata = B(:,:)/maxint;
else
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;
title('estimate image')

B = 0.7*MapDiff;
if upsample == 0
    B = imresize(B,2);
elseif upsample == -1
    B = imresize(B,4);
end
if isusecine == 1
    B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end
if focusroi == 1
    figure,imshow(abs(B),[])
    roi = images.roi.AssistedFreehand; draw(roi),title('choose ROI for analysis')
    maskn = createMask(roi);
    B = B.*maskn;
end

figure(22),subplot(2,3,6),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
    h = imshow(B(:,:)/ maxint,[0,1]);
    adata = B(:,:)/maxint;
else
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;
title('RMSE')



clear finalDMI
isshowAlltogether = 0;
if isshowAlltogether == 1
    B = cat(2,abs(outParams.species(1).amps),abs(outParams.species(2).amps),abs(outParams.species(3).amps));
    B(B>maxint) = maxint_i;
    
    if upsample == 0
        B = imresize(B,2);
    elseif upsample == -1
        B = imresize(B,4);
    end
    if isusecine == 1
        B = imresize(B,[384,192*3]); B = B(97:288,:);% comment this out if using the field map directly as background
    end
    if focusroi == 1, B = B.*cat(2,maskn,maskn,maskn); end
    
    A = zeros(size(B));A=double(cat(2,im,im,im));%A(33:96,:)=im;
    A = imresize(A,size(B));
    C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
    if scaleint == 1
        C = imfuse(A/max(max(A)),B/maxint,'ColorChannels',[1 2 0]);
    end
    figure(21),subplot(1,4,1),imshow(brighten(A,0.4),[]),subplot(1,4,2),imshow(B,[]),subplot(1,4,3),imshow(C,[])
    % roi = images.roi.AssistedFreehand; draw(roi)
    % maskroi = createMask(roi);
    % B = B.*maskroi;
    
    % for ii = 1:3; Ball(:,:,ii) = abs(outParams.species(ii).amps);end
    A=A-min(A(:)); A=A./max(A(:));
    A=repmat(A,[1,1,3]);
    
    subplot(1,4,4), imshow(brighten(A,0.4), []); hold on;
    % h = imshow(maskroi .* B(:,:) / max(max(B(:,:))), []);
    % adata = maskroi .* B(:,:) / max(max(B(:,:)));
    
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
    
    
    set(h, 'AlphaData', adata);
    axis equal; axis tight; colormap jet%parula;
    
    figure(22),imshow(brighten(A(end/4+1:3*end/4,:,:),0.4), []); hold on;
    if scaleint == 1
        h = imshow(B(end/4+1:3*end/4,:)/ maxint,[0,1]);
        adata = B(end/4+1:3*end/4,:)/maxint;
    else
        h = imshow(B(end/4+1:3*end/4,:)/ max(max(B(end/4+1:3*end/4,:))), []);
        adata = B(end/4+1:3*end/4,:) / max(max(B(end/4+1:3*end/4,:)));
    end
    
    set(h, 'AlphaData', adata);
    axis equal; axis tight; colormap jet%parula;
    
else   
    for Sp2Show = 1:3
        B = abs(outParams.species(Sp2Show).amps);
        
        B(B>maxint) = maxint_i;
        
        if upsample == 0
            B = imresize(B,2);
        elseif upsample == -1
            B = imresize(B,4);
        end
        if isusecine == 1
            B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
        end
        if focusroi == 1, B = B.*maskn; end
        
        A = zeros(size(B));A=double(im);%A(33:96,:)=im;
        A = imresize(A,size(B));
        C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
        if scaleint == 1
            C = imfuse(A/max(max(A)),B/maxint,'ColorChannels',[1 2 0]);
        end
        figure(21),subplot(1,4,1),imshow(brighten(A,0.4),[]),subplot(1,4,2),imshow(B,[]),subplot(1,4,3),imshow(C,[])
        % roi = images.roi.AssistedFreehand; draw(roi)
        % maskroi = createMask(roi);
        % B = B.*maskroi;
        
        % for ii = 1:3; Ball(:,:,ii) = abs(outParams.species(ii).amps);end
        A=A-min(A(:)); A=A./max(A(:));
        A=repmat(A,[1,1,3]);
        
        subplot(1,4,4), imshow(brighten(A,0.4), []); hold on;
        % h = imshow(maskroi .* B(:,:) / max(max(B(:,:))), []);
        % adata = maskroi .* B(:,:) / max(max(B(:,:)));
        
        h = imshow(B(:,:)/ max(max(B(:,:))), []);
        adata = B(:,:) / max(max(B(:,:)));
        
        
        set(h, 'AlphaData', adata);
        axis equal; axis tight; colormap jet%parula;
        
        figure(22),subplot(2,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
        if scaleint == 1
            h = imshow(B(:,:)/ maxint,[0,1]);
            adata = B(:,:)/maxint;
        else
            h = imshow(B(:,:)/ max(max(B(:,:))), []);
            adata = B(:,:) / max(max(B(:,:)));
        end
        
        set(h, 'AlphaData', adata);
        axis equal; axis tight; colormap jet%parula;
        if Sp2Show == 1, title('water')
        elseif Sp2Show == 2, title('lactate')
        elseif Sp2Show == 3, title('gluc')
        end
        
        finalDMI(Sp2Show,:,:)=B;
        
        RoiByRoiplay = 0;
        if RoiByRoiplay == 1
            newROIsep = 0;
            if Sp2Show == 1 && newROIsep == 1
                figure,imshow(abs(A),[])
                [maskSept, coordsx, coordsy]=roipoly();
                tempSeptm=zeros(192,192);
                for i = 1:length(coordsx)
                    tempSeptm(round(coordsy(i)),round(coordsx(i)))=1;
                end
                [maskSeptn, coordsxn,coordsyn]=roipoly();
                tempSeptmn=zeros(192,192);
                for i = 1:length(coordsxn)
                    tempSeptmn(round(coordsyn(i)),round(coordsxn(i)))=1;
                end
                save('F:\CVData\DMI\20250428_KR\raw\mask.mat','maskSept','tempSeptm','maskSeptn','tempSeptmn')
            else
                load('F:\CVData\DMI\20250428_KR\raw\mask.mat')
            end
            tempSept=B.*(1+tempSeptm+tempSeptmn);
            figure(23),subplot(1,3,Sp2Show),imshow(tempSept,[])
            SignalSept = B.*tempSeptm;SignalSept = SignalSept(:);SignalSept = SignalSept(SignalSept~=0);
            SignalSeptn = B.*tempSeptmn;SignalSeptn = SignalSeptn(:);SignalSeptn = SignalSeptn(SignalSeptn~=0);
            SignalSeptmask = B.*maskSept;SignalSeptmask = SignalSeptmask(:);SignalSeptmask = SignalSeptmask(SignalSeptmask~=0);
            SignalSeptnmask = B.*maskSeptn;SignalSeptnmask = SignalSeptnmask(:);SignalSeptnmask = SignalSeptnmask(SignalSeptnmask~=0);
            figure(24),subplot(1,3,Sp2Show),plot(SignalSept),hold on,plot(SignalSeptn,'--'),title(['dots,',num2str(mean(SignalSept)),',',num2str(std(SignalSept)),' vs',num2str(mean(SignalSeptn)),',',num2str(std(SignalSeptn))]),ylim([0,10])
            figure(25),subplot(1,3,Sp2Show),plot(SignalSeptmask),hold on,plot(SignalSeptnmask,'--'),title(['dots,',num2str(mean(SignalSeptmask)),',',num2str(std(SignalSeptmask)),' vs',num2str(mean(SignalSeptnmask)),',',num2str(std(SignalSeptnmask))]),ylim([0,10])
        end
        
        
        RoiByFreehand = 0;
        if RoiByFreehand == 1
            newROIsep = 0;
            if Sp2Show == 1 && newROIsep == 1
                figure,imshow(abs(A),[]),title('draw ROI RV, LV endo, LV epi, noise region')
                roi = images.roi.AssistedFreehand; draw(roi)
                RVroi = createMask(roi);
                roi = images.roi.AssistedFreehand; draw(roi)
                LVendoroi = createMask(roi);
                roi = images.roi.AssistedFreehand; draw(roi)
                LVepiroi = createMask(roi);
                roi = images.roi.AssistedFreehand; draw(roi)
                Noiseroi = createMask(roi);
                Myotisroi = LVepiroi - LVendoroi;
                
                save('F:\CVData\DMI\20250428_KR\raw\mask2.mat','RVroi','LVendoroi','Myotisroi','Noiseroi')
            else
                load('F:\CVData\DMI\20250428_KR\raw\mask2.mat')
            end
            
            % myocardial tissue
            tempSept1=B.*Myotisroi;
            figure(23),subplot(4,4,Sp2Show),imshow(tempSept1,[]),title(['tissue,',num2str(mean(tempSept1(:))/(size(Myotisroi,1)*size(Myotisroi,2))*(size(tempSept1,1)*size(tempSept1,2)))])
            
            % RV blood
            tempSept2=B.*RVroi;
            figure(23),subplot(4,4,4+Sp2Show),imshow(tempSept2,[]),title(['RV blood,',num2str(mean(tempSept2(:))/(size(RVroi,1)*size(RVroi,2))*(size(tempSept2,1)*size(tempSept2,2)))])
            
            % LV blood
            tempSept3=B.*LVendoroi;
            figure(23),subplot(4,4,8+Sp2Show),imshow(tempSept3,[]),title(['LV blood,',num2str(mean(tempSept3(:))/(size(LVendoroi,1)*size(LVendoroi,2))*(size(tempSept3,1)*size(tempSept3,2)))])
            
            % Noise
            tempSept4=B.*Noiseroi;
            figure(23),subplot(4,4,12+Sp2Show),imshow(tempSept4,[]),title(['noise,',num2str(mean(tempSept4(:))/(size(Noiseroi,1)*size(Noiseroi,2))*(size(tempSept4,1)*size(tempSept4,2)))])
            
        end
        
        
    end
end

figure,imshow(squeeze(finalDMI(1,:,:))./squeeze(finalDMI(3,:,:)),[])
figure,
imshow(brighten(A,0.4), []); hold on;
finalmask = (LVendoroi);%LVendoroi+RVroi+Myotisroi
h = imshow(finalmask.*squeeze(finalDMI(1,:,:))./squeeze(finalDMI(3,:,:)),[]);
adata = finalmask.*squeeze(finalDMI(1,:,:))./squeeze(finalDMI(3,:,:));
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;
% specNum = 1;% 1water 2dmso 3gluc
% figure(8),imshow(abs(outParams.species(specNum).amps),[]),colormap('jet'),set(gcf,'Position',[680,779,448,319])
% ax1 = axes('Parent',figure(8));
% ax2 = axes('Parent',figure(8));
% set(ax1,'Visible','off');
% set(ax2,'Visible','off');
% I = imshow(im,[],'Parent',ax2);colormap(ax2,gray)
% set(I,'AlphaData',0.5);
% imshow(abs(outParams.species(specNum).amps),'Parent',ax1,[]);colormap(ax1,jet)
% set(gcf,'Position',[680,779,448,319])

%% overlay display correction
Sp2Show = 3;threshold = 0.6;
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
    B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end
B = B(:,:)/ max(max(B(:,:)));
figure,plot(B(:));B(B>threshold)=threshold;
figure(22),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
    h = imshow(B(:,:)/ maxint,[0,maxint]);
    adata = B(:,:)/maxint;
else
    h = imshow(B(:,:)/ max(max(B(:,:))), []);
    adata = B(:,:) / max(max(B(:,:)));
end
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;
%%
figure,imshow(squeeze(sum(squeeze(abs(ImgRecon(1:10,1,1,:,:))),1)),[])
roi = images.roi.AssistedFreehand;
draw(roi)
smask = createMask(roi);
roi = images.roi.AssistedFreehand;
draw(roi)
nmask = createMask(roi);
ssfp = squeeze(ImgRecon(:,:,1,:,:));
k=1;
SNRssfp = zeros(1,size(ssfp,1)/k);
for i = 1:size(ssfp,1)/k
    im = squeeze(abs(sum(ssfp(k*i-k+1:k*i,1,:,:),1))).*smask; im = im(:); im = im(im~=0);im = mean(im);
    ns = squeeze(abs(sum(ssfp(k*i-k+1:k*i,1,:,:),1))).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
    SNRssfp(i) = im/ns;
end
figure,plot(SNRssfp),grid on

%% SNR GRE SSFP
% ImgRecon = squeeze(sum(ssfp,1));
% figure,imshow(squeeze(abs(ImgRecon(1,:,:))),[])
% roi = images.roi.AssistedFreehand;
% draw(roi)
% nmask = createMask(roi);
% roi = images.roi.AssistedFreehand;
% draw(roi)
% smask = createMask(roi);
SNRssfp = zeros(1,size(ssfp,1));
SNRgre = zeros(1,size(ssfp,1));
for i = 1:size(ssfp,1)
    im = squeeze(abs(sum(ssfp(1:i,1,:,:),1))).*smask; im = im(:); im = im(im~=0);im = mean(im);
    ns = squeeze(abs(sum(ssfp(1:i,1,:,:),1))).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
    SNRssfp(i) = im/ns;
    % im = squeeze(abs(sum(gre(1:i,1,:,:),1))).*smask; im = im(:); im = im(im~=0);im = mean(im);
    % ns = squeeze(abs(sum(gre(1:i,1,:,:),1))).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
    % SNRgre(i) = im/ns;
end
figure,plot(SNRssfp),hold on; plot(SNRgre),legend('SSFP','GRE'),grid on

%%
load('mydata_2.mat', 'outParams')
im = abs(outParams.species(1).amps).*smask; im = im(:); im = im(im~=0);im = mean(im);
ns = abs(outParams.species(1).amps).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
dhossfp = im/ns;
im = abs(outParams.species(1).amps).*smask2; im = im(:); im = im(im~=0);im = mean(im);
ns = abs(outParams.species(1).amps).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
dmsossfp = im/ns;

load('mydata_3.mat', 'outParams')
im = abs(outParams.species(1).amps).*smask; im = im(:); im = im(im~=0);im = mean(im);
ns = abs(outParams.species(1).amps).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
dhogre = im/ns;
im = abs(outParams.species(1).amps).*smask2; im = im(:); im = im(im~=0);im = mean(im);
ns = abs(outParams.species(1).amps).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
dmsogre = im/ns;
%%
%this is b0map stuff for later
%B0map is skipped for now!!
%from readB0data4T
if (0)% remove b0map phase important!!
    %load dwunewfirst4Tx.mat %this has b0 mean removed...  this is 11/18/21 data
    load('C:\Users\Dana Peters\Documents\papersandCode\20220620_084416_DMI_SSFP_1_2\dwunewjune204Tx');
    %this is 6/20 /22 data
    %load savemap; % what is left after the b0 map removes spatial variations...
    %what is savemap??
    
    % yeilds dwunew % in hz Rad
    %this has to also be removed... increasing with TE, it doesn't need to be
    %complex conjugated... outputParams.phasemap must already be the conj of
    %what the phase precession is...
    
    %this save map is only for coil 1 right now, each coil has different save
    %map...?possible?
    const=1;%exp(1i*(-2.1));
    freqoff=-2.1/(2*pi*(data.TE(2)-data.TE(1)))% 65 hz...
    % is this because I have the signs wrong on the ppm  (which happens to be 0,60??maybe...
    % is this because I have not removed the entire mean b0 from all slices...
    % a very strange comment that outparams.phase maap=exp(i2pi*gamB0dte
    % +i2/3)pi)
    data.TE
    %output of outparam.phasemap with no demodulation looks identical to
    %mymap=exp(-sqrt(-1)*dte*0.001.*(dwunewH2))*const; %note sign...
    offset=0; %50; %hz  from water towards lactate of the carrier frequency % 50 for 16!
    phioff=-offset*2*pi*(data.TE(2)-data.TE(1)); % the phase accrued by this.
    constoff=exp(1i*(phioff));% the correction to the data
    for te=1:NTEu,
        data.images(:,:,1,coil,te)=squeeze(imagecoilTE(:,:,1,coil,te)).*exp(-sqrt(-1)*data.TE(te).*dwunewH2)*power(const,te-1).*power(constoff,te-1);%.*conj(savemap);
        %use idealwithnoBnot
        %data.images(:,:,1,coil,te)=squeeze(imagecoilTE(:,:,1,coil,te)).*power(savemapi,te-1);
        if te<5
            imageTEnoB0(:,:,te)=squeeze(imagecoilTE(:,:,1,coil,te)).*exp(-sqrt(-1)*data.TE(te).*dwunewH2).*power(const,te-1);%.*conj(savemap);
            %imageTEnoB0(:,:,te)=squeeze(imagecoilTE(:,:,1,coil,te)).*power(savemapi,te-1);;
        end
    end
    if (0)
        %this works, if the b0 removed is all phase as estimated by ideal,
        %including b0 map and the const...
        CFmatrix=[0, -60]% water dmso
        CFmatrix=[0, -30 -60]% % water gluc dms0
        
        %CFmatrix=[0, 60]
        %CFmatrix=[60, 0]
        
        
        i=sqrt(-1);
        for ss=1:3,
            
            CF1=CFmatrix(ss);
            
            
            for pp=1:5,%NTEs, %get the ssfp signals
                
                %wei=wei*exp(-i*(phasematrixx(pp)));
                wei=exp(i*2*pi*((TEs(pp)-TEs(midte)))*.001*CF1); % account for receiver phase.
                
                weights(pp,ss)=wei;
                
            end
        end
        
        winv = (pinv(weights));
        
        
        %load ssfpimages57; (real data!)
        %load ssfpimagesjune757.mat
        
        
        clear result;% clear water;clear glucose;clear lactate;
        [Ny,Nx,dum]=size(imageTEnoB0(:,:,1));
        for xx=1:Nx,
            for yy=1:Ny,
                
                signalin= squeeze(imageTEnoB0(round(xx),round(yy),:));
                result =conj(mtimes(winv, signalin)); % trying to invert the matrix...
                water(xx,yy)=abs(result(3));
                glucose(coil, xx,yy)=abs(result(2));
                lactate(coil, xx,yy)=abs(result(1));
            end
        end
        % water=fliplr(water);
        % lactate=fliplr(lactate);
        % glucose=fliplr(glucose);
        %maxw=max(max(water));
        figure; subplot(1,3,1); axis equal;axis off;axis tight; subplot(1,3,2); axis off;
        imagesc(squeeze(lactate(coil,:,:))); axis equal;axis tight; title('water');axis off;subplot(1,3,3);imagesc(squeeze(glucose(coil,:,:)));axis equal;axis tight;title('DMSO');axis off;
        
        pause(2);% testing
        
    end
    
end% b0map not using!!
%%
%merge images

if (0)% I think this is to merge things
    mergeglucose=zeros(Nx,Nx);
    mergelactate=zeros(Nx,Nx);
    
    for coil=1:ncoils
        mergeglucose(:,:)=mergeglucose(:,:)+abs(squeeze(glucose(coil,:,:))).*abs(squeeze(glucose(coil,:,:)));
        mergelactate(:,:)=mergelactate(:,:)+abs(squeeze(lactate(coil,:,:))).*abs(squeeze(lactate(coil,:,:)));
    end
    mergeglucose=sqrt(mergeglucose);
    mergelactate=sqrt(mergelactate);
    maxg=max(max(mergeglucose));
    maxl=max(max(mergelactate));
    maxall=max([maxl,maxg]);
    figure; subplot(1,3,1); axis equal;axis off;axis tight; subplot(1,3,2);caxis([0,.7*maxall]); axis off;title('merged direct recon')
    imagesc(mergelactate); axis equal;axis tight; title('water');axis off;subplot(1,3,3);imagesc(mergeglucose);caxis([0,.7*maxall]);axis equal;axis tight;title('DMSO');axis off;
end






figure,imshow(cat(1,cat(2,brighten(abs(squeeze(ImgAll(1,1,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,2,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,3,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,4,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,5,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,6,33:96,:))),0.2)),cat(2,brighten(abs(squeeze(ImgAll(1,7,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,8,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,9,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,10,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,11,33:96,:))),0.2),brighten(abs(squeeze(ImgAll(1,12,33:96,:))),0.2))),[0,0.0006])