%%  Dixon reconstruction for X-Nuclei multi-echo SSFP
% Jie Xiang 05/09/2023, @Yale MRRC  
% single shot, multiple averages

clear
close all
clc

% ---- data path ----
% foldername = 'F:\CVData\DMI\20230608_MESSFP\raw\';
foldername = 'F:\CVData\DMI\20231010_pht\raw\';
files=dir([foldername,'*.dat']);
% files=dir('*.dat');
addpath(foldername);
fieldcor = 0; % use field map for frequency correction
use3=1; % 0 only two metabolites
subsign = 1; % water-dmso or -(water-dmso)

ppmoff=4.8%3.26;%ecarrier frequency water.
wa = 4.8; %metabolite ppm offset
dmso = 2.5; %
gluc = 3.8;
lac=1.3; % not used
% DMSO 2.5ppm
% glucose 3.8ppm



%%
for rep = 10:10%[1,3:11]%length(files)

% read data using mapVBVD
measfile = files(rep).name
twix = mapVBVD([foldername,measfile]) ;
% twix = mapVBVD(measfile) ;
% 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
% data = twix{1, end}.image(:,:,:,1,1,:,1,:,1,1,:,1,1,1,1,1); NoPhase = size(data,7);
% rawdata = twix{1, end}.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = twix.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(rawdata,11); rawdata = squeeze(rawdata); 

[Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
if size(rawdata,5) == 1
    rawdata = permute(rawdata,[1,2,3,5,4]);
    [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
end

temp = zeros(2*Nx,2*Ny,NoAverage,NoPhase,NoEcho);
temp(Nx/2+1:3*Nx/2,Ny/2+1:3*Ny/2,:,:, :) = rawdata;
rawdata = temp;
[Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata);

ImgRecon = zeros(NoAverage,NoEcho,NoPhase,Nx,Ny);
for naves = 1:NoAverage   
    for nechos = 1:NoEcho
        for nphases = 1:NoPhase
        ImgRecon(naves,nechos,nphases,:,:) = fft2c(squeeze(rawdata(:,:,naves,nphases,nechos)));
        end
    end   
end
ImgRecon = squeeze(sum(ImgRecon,1));
if size(ImgRecon,4) == 1
    ImgRecon = permute(ImgRecon,[1,4,2,3]);
end

naves = 1;
figure(1),subplot(1,2,1),imshow(cat(2,log(abs(squeeze(rawdata(:,:,naves,1,1)))),log(abs(squeeze(rawdata(:,:,naves,1,2)))),log(abs(squeeze(rawdata(:,:,naves,1,3))))),[])
title('Echo 1 - 3, kspace, 1st average')
figure(1),subplot(2,2,2),imshow(cat(2,squeeze(abs(ImgRecon(1,1,17:48,:))),squeeze(abs(ImgRecon(2,1,17:48,:))),squeeze(abs(ImgRecon(3,1,17:48,:)))),[])
title('Echo 1 - 3, magnitude')
figure(1),subplot(2,2,4),imshow(cat(2,squeeze(angle(ImgRecon(1,1,17:48,:))),squeeze(angle(ImgRecon(2,1,17:48,:))),squeeze(angle(ImgRecon(3,1,17:48,:)))),[])
title('Echo 1 - 3, phase')
set(gcf,'Position',[54,405,1113,357])

% ImgRecon = permute(ImgRecon,[2,3,4,5,1]);% x,y,z,coils,TE
ImgAll = ImgRecon;
NTEu=NoEcho; %number of TEs to use.
TEs = cell2mat(twix.hdr.MeasYaps.alTE(1:NoEcho));
TEsu=TEs(1:NTEu);

%% field map phase correction
if fieldcor == 1
load('Ex1_fieldmap.mat')
fieldmap = flipud(squeeze(mean(fieldmap,3)));
figure(2),imshow(fieldmap,[])
% fieldmap_dcm = 2*pi*fieldmap_dcm/max(max(fieldmap_dcm))-pi;
% 
% figure,subplot(1,2,1),imshow((1000*fieldmap/(2*pi*(6.500-4.040))),[])
% subplot(1,2,2),imshow((1000*fieldmap_dcm/(2*pi*(6.500-4.040))),[])

figure,imshow(abs(squeeze(ImgAll(nechos,1,:,:))),[])
% roi = images.roi.AssistedFreehand;
% draw(roi)
% pmask = createMask(roi);

exoff = 0;

fieldmap = fieldmap.*(4.10646/26.75105);%.*pmask;

fieldmap = fieldmap+exoff;
% fieldmap_dcm = fieldmap_dcm.*(4.10646/26.75105).*pmask;


ImgAll2 = ImgAll;
for nechos = 1:NoEcho
    ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*fieldmap*TEsu(nechos)/1000000);
%     ImgAll2(nechos,1,:,:)=squeeze(ImgAll2(nechos,1,:,:)).*exp(-1i*30*TEsu(nechos));
end
end
%%
for nphases = 1:NoPhase
% save([measfile,'.mat'],'ImgRecon')
if fieldcor == 1
    ImgRecon = permute(squeeze(ImgAll2(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
else
    ImgRecon = permute(squeeze(ImgAll(:,nphases,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
end
% --- ToDo ----
% --- Dixon fat water ---
%https://www.ismrm.org/workshops/FatWater12/data.htm
%water fat toolbox...
[Nxx,Nyy,Nzz,NoCoil,NoEcho]=size(ImgRecon);

midte=floor(NoEcho/2)+1;

mask=ones(Nxx,Nyy);

load('F:\CVCoding\Dixon_messfp\Reconstruction\mydata1.mat')%load data
%15/6.5
%99793782
data.TE=[];

% data.TE = (TEsu-TEsu(midte))*.001;
data.TE = (TEsu-TEsu(midte))*.000001;

data.images=[];
figure,
for te=1:NTEu
data.images(:,:,1,1,te)=squeeze(ImgRecon(:,:,1,1,te)).*mask;
subplot(1,NTEu,te); imagesc(angle(data.images(:,:,1,1,te)));axis equal;axis off;
end


yy=data.images;

data.images=single(yy);
% figure,
%imagesc(abs(data.images(:,:,1,1,1)));
data.FieldStrength=3; %this is for proton
% data.FieldStrength=2.333*(3/15.2) % this is for deuterium
data.FieldStrength = data.FieldStrength*6.536/42.577; % ratio of 2H and 1H

%2.34;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(foldername);
% seriesno=rep;
mydataname=sprintf('%s%d%s','mydata_',rep,'.mat');
save(mydataname, 'data');
%path(path,'F:\CVCoding\Dixon_messfp\Reconstruction\fwtoolbox_v1_code\tsao_jiang');


% using the measured ppm
% dmso = 4.8-(168-118)/(6.536*3);
% gluc = 4.8-(168-151)/(6.536*3);
% for ppmoff = -5:1:5
% ppmoff=4.8%3.26;%ecarrier frequency water.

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
figure;
nspecies=2;
if use3==1
    nspecies=3;
end
for i=1: nspecies
    %flipping to get into correct orientation!~!
    %%FLIPLR... REMOVING FLIP LR!!!!
    %outParams.species(i).amps=fliplr(outParams.species(i).amps);
       outParams.species(i).amps=(outParams.species(i).amps);
     
  maxi(i)=max(max( abs(outParams.species(i).amps)));
end
maxo=max(maxi);
 outParams.fiterror=(outParams.fiterror);
if use3==0 % a placeholder. 
    outParams.species(3).amps=0*outParams.species(2).amps; 
end
subplot(1,4,1); imagesc(abs(outParams.species(1).amps));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,.7*maxo]);
Dixon_D2O(:,:,nphases)=outParams.species(1).amps;

subplot(1,4,2);imagesc(abs(outParams.species(2).amps));
Dixon_DMSO(:,:,nphases)=outParams.species(2).amps;

axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,.7*maxo]);
subplot(1,4,3);
if use3==1
    imagesc(abs(outParams.species(3).amps));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
    Dixon_Gluc(:,:,nphases)=outParams.species(3).amps;
end
axis equal; axis off;caxis([0,.7*maxo]);
subplot(1,4,4);imagesc(abs(outParams.fiterror));caxis([0,.7*maxo]);axis equal; axis off;title('fit error');
Dixon_fitErr(:,:,nphases)=outParams.fiterror;
% outParams.species
end
save(mydataname,'algoParams', 'outParams','-append');

% end
end

%% overlay images
load('mydata_3.mat','im')
figure(1),imshow(abs(squeeze(im(:,:))),[]),colormap('gray'),set(gcf,'Position',[680,779,448,319])
for nfig = 2:2
load(['mydata_',num2str(nfig),'.mat'])

for waterdmso = 1:2 % 1water 2dmso
if waterdmso == 1
figure(4*nfig+2*waterdmso),imshow(abs(outParams.species(waterdmso).amps),[0,0.00014]),colormap('jet'),set(gcf,'Position',[680,779,448,319])
elseif waterdmso == 2
    figure(4*nfig+2*waterdmso),imshow(abs(outParams.species(waterdmso).amps),[0,0.00028]),colormap('jet'),set(gcf,'Position',[680,779,448,319])
end
ax1 = axes('Parent',figure(4*nfig+2*waterdmso+1));
ax2 = axes('Parent',figure(4*nfig+2*waterdmso+1));
set(ax1,'Visible','off');
set(ax2,'Visible','off');
I = imshow(abs(squeeze(im(:,:))),[],'Parent',ax2);colormap(ax2,gray)
set(I,'AlphaData',0.5);
if waterdmso == 1
imshow(abs(outParams.species(waterdmso).amps),[0,0.00014],'Parent',ax1);colormap(ax1,jet)
elseif waterdmso == 2
imshow(abs(outParams.species(waterdmso).amps),[0,0.00028],'Parent',ax1);colormap(ax1,jet)
end
set(gcf,'Position',[680,779,448,319])
end
end

%% SNR GRE SSFP
load('SNRcalc.mat')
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
im = squeeze(abs(sum(gre(1:i,1,:,:),1))).*smask; im = im(:); im = im(im~=0);im = mean(im);
ns = squeeze(abs(sum(gre(1:i,1,:,:),1))).*nmask; ns = ns(:); ns = ns(ns~=0); ns = std(ns);
SNRgre(i) = im/ns;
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