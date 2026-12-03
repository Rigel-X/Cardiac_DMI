%%
clear
close all
clc

% ---- data path read for data file reading ----
foldername = 'F:\CVData\DMI\20250428_KR\raw\';
files=dir([foldername,'*.dat']);
addpath(foldername);

cutksp = 0;

gyro1H = 42.577478518;
gyro2H = 6.535902854;

%% field map from 2D recon
fieldcor3D = 1; % B0 map correction
if fieldcor3D == 1
    subsign = 1; % water-dmso or -(water-dmso)
    ppmoff=3.8;%+8/18.92;%3.26;%ecarrier frequency water.
    wa = 4.8; dmso = 1.3; %dmso2.5 fat1.3 acetate 1.8 glutamate2.3
    gluc = 3.8;%metabolite ppm offset
    lac=1.3; % not used
    use3=1; % 0 only two metabolites
    fieldcor = 0;
    reconlist = [4];
    upsample = 1; % -1 down-sample, 1 upsample, 0 nothing
    fermifilter = 1;% fermi filter
    
    for rep = reconlist%[1,3:11]%length(files)
        % read data using mapVBVD
        measfile = files(rep).name;
        twix1 = mapVBVD([foldername,measfile]);
        disp(['----- Center frequency = ',num2str(twix1.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
        disp(['----- TR = ',num2str(twix1.hdr.Protocol.lTR),' -----']) % NOT RIGHT
        
        for i = 3:100, close(figure(i)),end
        % 11-D raw data: (Col) (Cha) (Lin) (Sli) Par (Ave) (Phs) (Eco) Rep Set (Seg)
        rawdata = twix1.image(:,1,:,:,1,:,:,:,1,1,:,1,1,1,1,1);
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
        
        removeStm = 0;
        if removeStm == 1
            figure,imshow(squeeze(abs(ImgRecon(1,1,:,:))),[])
            roi = images.roi.AssistedFreehand; draw(roi)
            maskn = createMask(roi);
            maskn = 1-maskn;
            for i = 1:NoEcho, ImgRecon(i,1,:,:)=squeeze(ImgRecon(i,1,:,:)).*maskn; end
        end
        
        
        ImgAll = ImgRecon;
        NTEu=NoEcho; %number of TEs to use.
        TEs = cell2mat(twix1.hdr.MeasYaps.alTE(1:NoEcho));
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
                maxi(i)=max(max( abs(outParams.species(i).amps)));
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
            
            figure,imagesc(cat(2,img1(Nx/4+10:3*Nx/4,:),img2(Nx/4+10:3*Nx/4,:),img3(Nx/4+10:3*Nx/4,:))),axis equal,axis tight,axis off
            
            fieldmap2 = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix1.hdr.MeasYaps.alTE(2))-cell2mat(twix1.hdr.MeasYaps.alTE(1))));
            
            if fieldcor == 1
                figure(2),subplot(1,4,4),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz after correction'),colorbar
            else
                figure(2),subplot(1,4,3),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz'),colorbar
            end
            
            % stophere
            
            save(mydataname,'algoParams', 'outParams','-append');
            
        end
        
        % end
        % end
    end
    fieldmap = fieldmap2; %(128,64)
end



%% read 3D image data
subsign = 1; % water-dmso or -(water-dmso)
lac=1.3; gluc=3.8; wa=4.8;
freq0=18.92; %center frequency;
ppmoff = 3.8;
CFmatrix=[gluc, wa, lac]-ppmoff;
CFmatrix = CFmatrix.*freq0;

use3=1; % 0 only two metabolites
fieldcor = 1; % B0 map correction
reconlist = [2];
slicN = 5;
upsample = 1; % -1 down-sample, 1 upsample, 0 nothing
fermifilter = 1;% fermi filter

for rep = reconlist%[1,3:11]%length(files)
    % read data using mapVBVD
    measfile = files(rep).name;
    twix2 = mapVBVD([foldername,measfile]);
    disp(['----- Center frequency = ',num2str(twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
    disp(['----- TR = ',num2str(twix2.hdr.Protocol.lTR),' -----']) % NOT RIGHT
    
    if fieldcor == 1
        fieldmapfinal = fieldmap + twix1.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency.*(gyro2H/gyro1H)-twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
        % fieldmapfinal = fieldmap;
    end
    
    for i = 3:100, close(figure(i)),end
    % 11-D raw data: (Col) (Cha) (Lin) (Sli) Par (Ave) (Phs) (Eco) Rep Set (Seg)
    rawdata = twix2.image(:,:,:,:,:,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
    rawdata = sum(sum(rawdata,11),7); rawdata = squeeze(rawdata);
    
    [Nx, Ny, Nz, NoAverage,NoEcho] = size(rawdata);
    
    if fermifilter == 1
        fermi1 = 0.45;	% Constants to control fermi filter
        fermi2 = 10; % if this is larger--fall off is steeper
        fermi = zeros(Nx, Ny);
        % Set up the fermi filter matrix
        % NOTE: This uses half the image dimensions.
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
            for nz = 1:Nz
                for naverages = 1:NoAverage
                    rawdata(:,:,nz,naverages,ntes)=rawdata(:,:,nz,naverages,ntes).*fermi;
                end
            end
        end
        figure,subplot(1,5,1),imshow(fermi,[]);
        subplot(1,5,2),imshow(squeeze(abs(sum(rawdata(:,:,Nz/2,:,1),4))),[]);
        subplot(1,5,4),imshow(fermi.*squeeze(abs(sum(rawdata(:,:,Nz/2,:,1),4))),[]);
        subplot(1,5,3),imshow(fft2c(squeeze(abs(sum(rawdata(:,:,Nz/2,:,1),4)))),[]);
        subplot(1,5,5),imshow(fft2c(fermi.*squeeze(abs(sum(rawdata(:,:,Nz/2,:,1),4)))),[]);
    end
    
    if upsample == 1% zero fill, up-sample
        temp = zeros(2*Nx,2*Ny,Nz,NoAverage,NoEcho);
        temp(Nx/2+1:3*Nx/2,Ny/2+1:3*Ny/2,:,:,:) = rawdata;
        % temp = zeros(4*Nx,4*Ny,NoAverage,NoPhase,NoEcho);
        % temp(3*Nx/2+1:5*Nx/2,3*Ny/2+1:5*Ny/2,:,:, :) = rawdata;
        rawdata = temp; clear temp
    elseif upsample == -1
        % down-sample, match csi_fid
        rawdata = rawdata(17:48,9:24,:,:,:);
    end
    
    [Nx, Ny, Nz, NoAverage, NoEcho] = size(rawdata);
    
    figure,imshow(abs(squeeze(rawdata(:,:,Nz/2,1,1))),[])
    
    ImgRecon = zeros(NoAverage,NoEcho,Nx,Ny,Nz);
    % ImgRecon = zeros(NoAverage,NoEcho,Nx,Ny);Nz=1;
    for naves = 1:NoAverage
        for nechos = 1:NoEcho
            ImgRecon(naves,nechos,:,:,:) = fftshift(fftn(fftshift(squeeze(rawdata(:,:,:,naves,nechos)))));
            %         ImgRecon(naves,nechos,:,:) = fftshift(fft2(fftshift(squeeze(rawdata(:,:,7,naves,nechos)))));
        end
    end
    
    % ImgRecon = squeeze(sum(ImgRecon,3));% add phases together
    
    ImgRecon = permute(squeeze(sum(ImgRecon,1)),[1,4,2,3]);% -> [Te, Nz, Nx, Ny]
    
    
    removeStm = 0;
    if removeStm == 1
        figure,imshow(squeeze(abs(ImgRecon(1,Nz/2,:,:))),[])
        roi = images.roi.AssistedFreehand; draw(roi)
        maskn = createMask(roi);
        maskn = 1-maskn;
        for i = 1:NoEcho, ImgRecon(i,ceil(Nz/2),:,:)=squeeze(ImgRecon(i,ceil(Nz/2),:,:)).*maskn; end
    end
    
    
    ImgAll = ImgRecon;
    NTEu=NoEcho; %number of TEs to use.
    TEs = cell2mat(twix2.hdr.MeasYaps.alTE(1:NoEcho));
    TEsu=TEs(1:NTEu);
    
    if fieldcor == 1
        ImgAll2 = ImgAll;
        fieldmapfinal = imresize(fieldmapfinal,[size(ImgAll,3),size(ImgAll,4)]);
        fieldmapfinal = repmat(fieldmapfinal,[1,1,size(ImgAll,2)]);
        for nechos = 1:NoEcho
            for nz = 1:Nz
                ImgAll2(nechos,nz,:,:)=squeeze(ImgAll(nechos,nz,:,:)).*exp(-1i*2*pi*fieldmapfinal(:,:,nz)*TEsu(nechos)/1000000);
            end
        end
    end
    %
    for nz = slicN:slicN%1:Nz
        % --- direct recon ---
        % three frequencies of three species (glucose/water/lactate)
        TEs = TEsu/1000;
        
        clear weights
        for ss=1:length(CFmatrix)%for each species
            CF1=CFmatrix(ss);
            for pp=1:NTEu %for each TE
                %wei=wei*exp(-i*(phasematrixx(pp)));
                %         weights(pp,ss)=exp(1i*2*pi*(TEs(pp)-TEs(3))*.001*CF1).*ssfpresp(ss); % account for receiver phase.
                weights(pp,ss)=exp(1i*2*pi*(TEs(pp)-TEs(3))*.001*CF1);%.*ssfpresp(ss); % account for receiver phase.
            end
        end
        
        winv = pinv(weights); % direct pseudo-inverse
        winv2 = pinv(transpose(weights)*weights+0.*eye(length(CFmatrix)))*transpose(weights); % regularized least square, x=(A^TA+?I)^(?1)A^Tb
        
        %signal(x,y)=results(x,y)*weight(x,Y);
        
        % signal (measured) is 1 x NTes.
        %results=1 x 3 (the amplitudes of each metabolite)
        %weight= 3 x 5  (related to the phase accmulation for each metabolite at each te).
        
        %imageTEnoB0--images with B0 removed at each TE.
        %load these.
        if fieldcor == 0
            imageTEnoB0 = permute(squeeze(ImgAll(:,nz,:,:)),[2,3,1]);% x,y,TE
        else
            imageTEnoB0 = permute(squeeze(ImgAll2(:,nz,:,:)),[2,3,1]);% x,y,TE
        end
        clear result; clear water;clear glucose;clear lactate;
        [Nx,Ny,dum]=size(imageTEnoB0);
        for xx=1:Nx
            for yy=1:Ny
                signalin= squeeze(imageTEnoB0(round(xx),round(yy),:));
                %         result =conj(winv*signalin); % trying to invert the matrix...moore penrose pseudo inverse
                result =winv2*signalin;
                water(xx,yy)=abs(result(2));
                glucose(xx,yy)=abs(result(1));
                lactate(xx,yy)=abs(result(3));
            end
        end
        % water=fliplr(water);
        % lactate=fliplr(lactate);
        % glucose=fliplr(glucose);
        maxw=max(max(water));
        maxg=max(max(glucose));
        maxl=max(max(lactate));
        maxall=max([maxw,maxg]);
        figure; subplot(1,3,1); imagesc(water);title('water');axis equal;axis off;axis tight;
        subplot(1,3,2); axis off;imagesc(glucose);axis equal;axis tight;title('glucose');axis off;
        subplot(1,3,3); axis off;imagesc(lactate);axis equal;axis tight;title('lactate');axis off;
        
        % pause(2);% testing
        %
        outParams.species(1).amps=water;
        outParams.species(2).amps=glucose;
        outParams.species(3).amps=lactate;
        %
        save(['directrecon_',num2str(rep)], 'outParams');       
    end
    
    % end
    % end
end



