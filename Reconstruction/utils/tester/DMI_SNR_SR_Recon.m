%%  Dixon reconstruction for X-Nuclei multi-echo SSFP
% Jie Xiang 07/24/2024, SNR-unit recon using Pseudo Replica method
% single coil, no 

% Jie Xiang 12/10/2023, @Yale MRRC  
% single shot, multiple averages

% Output: (1)TE images (2)B0 map in 2H Hz from gre_field_map and IDEAL
% (3)display carrier frequency and TR (4)Recon results w/ and w/o B0 correction
% (5) overlay the reconstructed DMI images with the structural images
% Also can you test, now that the TEs are correct, whether shifting the carrier freq ppmoff influences the recon some???(strange that it did not).

clear
close all
clc

% ---- 1 data path read for data file reading ----
foldername = 'F:\CVData\DMI\20240724_Acetate\raw\';
files=dir([foldername,'*.dat']);
addpath(foldername);

datanum = 2; % to be reconstructed

cutksp = 0;
subsign = 1; % water-dmso or -(water-dmso)
ppmoff=1.8;%3.26;%ecarrier frequency water.
wa = 4.8; dmso = 1.8; %dmso2.5 fat1.3 acetate 1.8

gluc = 3.8;%metabolite ppm offset
lac=1.3; acet=1.8;% not used
use3=0; % 0 only two metabolites
fieldcor = 1; % B0 map correction

% ---- 2 read data using mapVBVD ----
measfile = files(datanum).name;
twix = mapVBVD([foldername,measfile]); 
disp(['----- Center frequency = ',num2str(twix.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
disp(['----- TR = ',num2str(twix.hdr.Protocol.lTR),' -----']) % NOT RIGHT

% 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
rawdata = twix.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(rawdata,11); rawdata = squeeze(rawdata); 

[Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
if size(rawdata,5) == 1
    rawdata = permute(rawdata,[1,2,3,5,4]);
    [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
end

temp = zeros(2*Nx,2*Ny,NoAverage,NoPhase,NoEcho);
temp(Nx/2+1:3*Nx/2,Ny/2+1:3*Ny/2,:,:, :) = rawdata;
rawdata = temp; clear temp
[Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);

noise = twix.noise(:); size(noise) % noise data, single coil, 64 samples
NoiseStd = sqrt(sum(noise.*conj(noise))/length(noise));

% ---- 3 gre field map and display B0 ----
load('Ex1_fieldmap.mat','fieldmap','im')
% load('Ex1_fieldmap.mat')
fieldmap = squeeze(mean(fieldmap,3));
figure(2),subplot(1,4,1),imshow(fieldmap,[]),title('B0 1H in Hz'),colorbar

fieldmap = fieldmap.*(4.10646/26.75105);%.*pmask;
figure(2),subplot(1,4,2),imshow(fieldmap,[]),title('B0 2H in Hz'),colorbar

fieldmap = imtranslate(fieldmap,[0, 0]);



% ---- reconstruct selected MESSFP data using Pesudo Replica ----
reps = 10;
for r=1:reps
    for i = 3:6, close(figure(i)),end
    fprintf('Running pseudo replica %d/%d\n',r,reps);
    NoiseAdd = NoiseStd*complex(randn([Nx, Ny, NoAverage,NoPhase, NoEcho]),randn([Nx, Ny, NoAverage,NoPhase, NoEcho]));

    rawdataAdd = NoiseAdd + rawdata;

ImgRecon = zeros(NoAverage,NoEcho,NoPhase,Nx,Ny);
for naves = 1:NoAverage   
    for nechos = 1:NoEcho
        for nphases = 1:NoPhase
        ImgRecon(naves,nechos,nphases,:,:) = fft2c(squeeze(rawdataAdd(:,:,naves,nphases,nechos)));
        end
    end   
end

ImgRecon = squeeze(sum(ImgRecon,1));
if size(ImgRecon,4) == 1
    ImgRecon = permute(ImgRecon,[1,4,2,3]); % -> [Te, phase, Nx, Ny]
end

ImgRecon_rep(:,:,r) = squeeze(ImgRecon(1,1,Nx/4+1:3*Nx/4,:));
% figure,imshow(squeeze(NoiseAdd(:,:,1,1,1)),[])
% figure,imshow(squeeze(rawdata(:,:,1,1,1)),[])
% figure,imshow(squeeze(rawdataAdd(:,:,1,1,1)),[])
% figure,imshow(squeeze(abs(ImgRecon_rep(:,:,1))),[])
% 
% ImgAll = ImgRecon;
% NTEu=NoEcho; %number of TEs to use.
% TEs = cell2mat(twix.hdr.MeasYaps.alTE(1:NoEcho));
% TEsu=TEs(1:NTEu);
% 
% % x=squeeze(abs(ImgAll(1,1,:,:)));x1=x.*masks;x2=x.*maskn;
% % SNR = mean(mean(x1(:)))/std(x2(:))
% 
% 
% % field map phase correction
% % for fieldcor = 0:0
% 
% % figure(3),imshow(abs(squeeze(ImgAll(1,1,:,:))),[])
% ImgAll2 = ImgAll;
% for nechos = 1:NoEcho
%     ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*fieldmap*TEsu(nechos)/1000000);
% end
% 
% for nphases = 1:NoPhase
% if fieldcor == 1
%     disp('----- w/ field map correction -----')
%     ImgRecon = permute(squeeze(ImgAll2(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
% else
%     disp('----- w/o field map correction -----')
%     ImgRecon = permute(squeeze(ImgAll(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
% end
% 
% % --- Dixon fat water ---
% %https://www.ismrm.org/workshops/FatWater12/data.htm water fat toolbox...
% [Nxx,Nyy,Nzz,NoCoil,NoEcho]=size(ImgRecon);
% 
% midte=floor(NoEcho/2)+1;
% mask=ones(Nxx,Nyy);
% 
% load('F:\CVCoding\Dixon_messfp\Reconstruction\mydata1.mat')%load data
% data.TE=[];data.images=[];
% % data.TE = (TEsu-TEsu(midte))*.001;
% data.TE = (TEsu)*.000001;
% 
% figure(3),
% if fieldcor == 1, figure(5), end
% for te=1:NTEu
% data.images(:,:,1,1,te)=squeeze(ImgRecon(:,:,1,1,te)).*mask;
% subplot(2,NTEu,te); imagesc(abs(data.images(:,:,1,1,te))),title(['TE = ',num2str(TEsu(te)/1000),'ms']);
% subplot(2,NTEu,NTEu+te); imagesc(angle(data.images(:,:,1,1,te)));axis equal;axis off;
% end
% 
% yy=data.images;
% data.images=single(yy);
% data.FieldStrength=3; %this is for proton
% % data.FieldStrength=2.333*(3/15.2) % this is for deuterium
% data.FieldStrength = data.FieldStrength*6.536/42.577; % ratio of 2H and 1H
% 
% %2.34;%1.5T=63MHz-->98MHz=2.3333T
% data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
% %delete('mydata.mat');
% cd(foldername);
% mydataname=sprintf('%s%d%s%d%s','mydata_',datanum,'_',fieldcor,'.mat');
% % save(mydataname, 'data');
% clear algoParams;
% 
% if (0)
% outParams=testHierarchicalIDEAL;
% else
%     
% % + -    
% algoParams.species(1).name = 'water';
% algoParams.species(1).frequency =subsign*(wa-ppmoff);
% algoParams.species(1).relAmps = 1;
% algoParams.species(2).name = 'dmso';
% algoParams.species(2).frequency =subsign*(dmso-ppmoff);
% % algoParams.species(2).name = 'dmso';
% % algoParams.species(2).frequency =subsign*(dmso-ppmoff);
% algoParams.species(2).relAmps = 1;
% if use3==1
% algoParams.species(3).name = 'gluc';
% algoParams.species(3).relAmps = 1;
% algoParams.species(3).frequency= subsign*(gluc-ppmoff);
% end
% algoParams.AssumeSinglePeakAsWater=0;%turn on when needed..
% 
% [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);
% if algoParams.AssumeSinglePeakAsWater==1
%     outParams.species(2).amps=0*outParams.species(2).amps;
%     if use3==1
%         outParams.species(3).amps=0*outParams.species(3).amps;
%     end
%     magimage=0*outParams.species(3).amps;
%     for te=1:NoEcho
%         magimage=magimage+imageTE(:,:,te).*conj(imageTE(:,:,te));
%     end
%     magimage=sqrt(magimage);
%     outParams.species(1).amps=magimage;    
% end
% end
% 
% nspecies=2;
% if use3==1
%     nspecies=3;
% end
% for i=1: nspecies
%        outParams.species(i).amps=(outParams.species(i).amps);   
%   maxi(i)=max(max( abs(outParams.species(i).amps)));
% end
% maxo=max(maxi);
%  outParams.fiterror=(outParams.fiterror);
% if use3==0 % a placeholder. 
%     outParams.species(3).amps=0*outParams.species(2).amps; 
% end
% 
% if fieldcor == 1
%     close(figure(6)),figure(6), 
% else
%     close(figure(4)),figure(4),
% end
% % 
% % img1 = imgaussfilt(abs(outParams.species(1).amps));
% % img2 = imgaussfilt(abs(outParams.species(2).amps));
% % img3 = imgaussfilt(abs(outParams.species(3).amps));
% img1 = (abs(outParams.species(1).amps));
% img2 = (abs(outParams.species(2).amps));
% if use3==1
% img3 = (abs(outParams.species(3).amps));
% end
% 
% 
% img1_r(:,:,r)=outParams.species(1).amps(Nx/4+1:3*Nx/4,:);
% img2_r(:,:,r)=outParams.species(2).amps(Nx/4+1:3*Nx/4,:);
% if use3==1,img3_r(:,:,r)=outParams.species(3).amps(Nx/4+1:3*Nx/4,:);end
% 
% maxint = max(max(img1(:)),max(img2(:)));
% if use3==1, maxint = max(max(img1(:)),max(img2(:)),max(img3(:)));end
% subplot(1,4,1); imagesc(img1(Nx/4+1:3*Nx/4,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
% % subplot(1,4,1); imagesc(img1(:,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
% Dixon_D2O(:,:,nphases)=outParams.species(1).amps;
% 
% subplot(1,4,2);imagesc(img2(Nx/4+1:3*Nx/4,:));
% % subplot(1,4,2);imagesc(img2(:,:));
% Dixon_DMSO(:,:,nphases)=outParams.species(2).amps;
% 
% axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,maxint]);%caxis([0,.7*maxo]);
% subplot(1,4,3);
% if use3==1
%     imagesc(img3(Nx/4+1:3*Nx/4,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
% %     imagesc(img3(:,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
%     Dixon_Gluc(:,:,nphases)=outParams.species(3).amps;
% end
% axis equal; axis off;caxis([0,maxint]);%caxis([0,.7*maxo]);
% subplot(1,4,4);imagesc(abs(outParams.fiterror));caxis([0,.7*maxo]);axis equal; axis off;title('fit error');
% Dixon_fitErr(:,:,nphases)=outParams.fiterror;
% % outParams.species
% 
% fieldmap2 = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix.hdr.MeasYaps.alTE(2))-cell2mat(twix.hdr.MeasYaps.alTE(1))));
% 
% if fieldcor == 1
%     figure(2),subplot(1,4,4),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz after correction'),colorbar
% else
%     figure(2),subplot(1,4,3),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz'),colorbar 
% end
% end
end

%
% ImgRecon_repc = ImgRecon_rep./mean(abs(ImgRecon_rep(:)));
ImgRecon_repc = ImgRecon_rep;
baseline = sum(ImgRecon_repc,3)/reps;
g = std(abs(ImgRecon_repc) + max(abs(ImgRecon_repc(:))),[],3); %Measure variation, but add offset to create "high snr condition"
% g(g < eps) = 1;
ImgSNR = abs(baseline)./g;
figure,subplot(1,3,1),imshow(ImgSNR,[])

% img1_rc = abs(img1_r)./mean(abs(img1_r(:)));
% baseline = sum(img1_rc,3)/reps;
% g = std(abs(img1_rc + max(abs(img1_rc(:)))),[],3); %Measure variation, but add offset to create "high snr condition"
% % g(g < eps) = 1;
% Img1SNR = abs(baseline)./g;
% subplot(1,3,2),imshow(Img1SNR,[])
% 
% img2_rc = img2_r./mean(abs(img2_r(:)));
% baseline = sum(img2_rc,3)/reps;
% g = std(abs(img2_rc) + max(abs(img2_rc(:))),[],3); %Measure variation, but add offset to create "high snr condition"
% % g(g < eps) = 1;
% Img2SNR = abs(baseline)./g;
% subplot(1,3,3),imshow(Img2SNR,[])
% 
% save(mydataname,'ImgSNR','Img1SNR','Img2SNR','-append');

