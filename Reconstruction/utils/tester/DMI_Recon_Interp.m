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
foldername = 'F:\CVData\DMI\20240726_HZ\raw\';
files=dir([foldername,'*.dat']);
addpath(foldername);

cutksp = 0;

%% ---- gre field map and display B0 ----
filenumber = 7; %16 in 20231010, 3 in HZ
measfile = files(filenumber).name;
twix = mapVBVD([foldername,measfile]) ;

% 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
% rawdata = twix.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = twix{1,end}.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(sum(rawdata,11),6);
rawdata = squeeze(rawdata); % [Nx,coil,Ny,Te]
% rawdata = squeeze(sum(rawdata,4));
% use below in triggered field map
% rawdata = sum(rawdata,7);rawdata = sum(rawdata,4);rawdata = squeeze(rawdata);rawdata = squeeze(rawdata(:,:,:,6,:));
[Nx,NoCoil,Ny,Nte] = size(rawdata);

temp = zeros(3*Nx,NoCoil,3*Ny,Nte);temp(Nx+1:2*Nx,:,Ny+1:2*Ny,:)=rawdata;
rawdata = temp; [Nx,NoCoil,Ny,Nte] = size(rawdata);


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

im = zeros(Nx,Ny,NoCoil);
for nc = 1:size(rawdata,2)
%     rawdata(:,nc,:,1)=imgaussfilt(real(squeeze(rawdata(:,nc,:,1))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,1))));
%     rawdata(:,nc,:,2)=imgaussfilt(real(squeeze(rawdata(:,nc,:,2))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,2))));
fieldmapraw = angle(fft2c(squeeze(rawdata(:,nc,:,2)))./fft2c(squeeze(rawdata(:,nc,:,1))));
fieldmap(:,:,nc) = 1000000*((fieldmapraw))./(2*pi*(cell2mat(twix{1,end}.hdr.MeasYaps.alTE(2))-cell2mat(twix{1,end}.hdr.MeasYaps.alTE(1))));

im(:,:,nc) = abs(fft2c(squeeze(rawdata(:,nc,:,1))));
figure(1),
subplot(1,4,1),imshow(abs(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
subplot(1,4,2),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
subplot(1,4,3),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,2)))),[])
subplot(1,4,4),imshow(squeeze(fieldmap(:,:,nc)),[])
end

im = squeeze(sum(im.^2,3));

% load('Ex1_fieldmap.mat')
fieldmap = squeeze(mean(fieldmap,3));
% fieldmap = imresize(fieldmap,[384,192]);

figure(2),subplot(1,4,1),imshow(fieldmap,[]),title('B0 1H in Hz'),colorbar

% roi = images.roi.AssistedFreehand;
% draw(roi)
% pmask = createMask(roi);
fieldmap = fieldmap.*(4.10646/26.75105);%.*pmask;
exoff = 0; fieldmap = fieldmap+exoff;

% fieldmap = imgaussfilt(fieldmap);
figure(2),subplot(1,4,2),imshow(fieldmap,[]),title('B0 2H in Hz'),colorbar
clc

fieldmap = imtranslate(fieldmap,[0, 0]);

save('Ex1_fieldmap.mat','fieldmap','im')

%% ---- reconstruct selected MESSFP data ----
subsign = 1; % water-dmso or -(water-dmso)
ppmoff=4.8;%3.26;%ecarrier frequency water.
wa = 4.8; dmso = 1.3; %dmso2.5 fat1.3 acetate 1.8
gluc = 3.8;%metabolite ppm offset
lac=1.3; % not used
use3=0; % 0 only two metabolites
fieldcor = 1; % B0 map correction
reconlist = [6];

for i = 3:6, close(figure(i)),end
for rep = reconlist%[1,3:11]%length(files)

% read data using mapVBVD
measfile = files(rep).name;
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

temp = zeros(3*Nx, 3*Ny, NoAverage,NoPhase, NoEcho);temp(Nx+1:2*Nx,Ny+1:2*Ny,:,:,:)=rawdata;
rawdata = temp; [Nx, Ny, NoAverage,NoPhase, NoEcho] = size(rawdata); clear temp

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
    ImgRecon = permute(ImgRecon,[1,4,2,3]); % -> [Te, phase, Nx, Ny]
end

ImgAll = ImgRecon;
NTEu=NoEcho; %number of TEs to use.
TEs = cell2mat(twix.hdr.MeasYaps.alTE(1:NoEcho));
TEsu=TEs(1:NTEu);

% x=squeeze(abs(ImgAll(1,1,:,:)));x1=x.*masks;x2=x.*maskn;
% SNR = mean(mean(x1(:)))/std(x2(:))


% field map phase correction
% for fieldcor = 0:0

% figure(3),imshow(abs(squeeze(ImgAll(1,1,:,:))),[])
if fieldcor == 1
ImgAll2 = ImgAll;
for nechos = 1:NoEcho
    ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*fieldmap*TEsu(nechos)/1000000);
end
end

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
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(foldername);
mydataname=sprintf('%s%d%s%d%s','mydata_',rep,'_',fieldcor,'.mat');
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
if use3==1, maxint = max(max(img1(:)),max(img2(:)),max(img3(:)));end
subplot(1,4,1); imagesc(img1(Nx/4+1:3*Nx/4,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
% subplot(1,4,1); imagesc(img1(:,:));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,0.3*maxint]);%caxis([0,.7*maxo]);
Dixon_D2O(:,:,nphases)=outParams.species(1).amps;

subplot(1,4,2);imagesc(img2(Nx/4+1:3*Nx/4,:));
% subplot(1,4,2);imagesc(img2(:,:));
Dixon_DMSO(:,:,nphases)=outParams.species(2).amps;

axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,maxint]);%caxis([0,.7*maxo]);
subplot(1,4,3);
if use3==1
    imagesc(img3(Nx/4+1:3*Nx/4,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
%     imagesc(img3(:,:));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
    Dixon_Gluc(:,:,nphases)=outParams.species(3).amps;
end
axis equal; axis off;caxis([0,maxint]);%caxis([0,.7*maxo]);
subplot(1,4,4);imagesc(abs(outParams.fiterror));caxis([0,.7*maxo]);axis equal; axis off;title('fit error');
Dixon_fitErr(:,:,nphases)=outParams.fiterror;
% outParams.species

fieldmap2 = 1000000*((angle(outParams.phasemap)))./(2*pi*(cell2mat(twix.hdr.MeasYaps.alTE(2))-cell2mat(twix.hdr.MeasYaps.alTE(1))));

if fieldcor == 1
    figure(2),subplot(1,4,4),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz after correction'),colorbar
else
    figure(2),subplot(1,4,3),imshow(fieldmap2,[]),title('B0 2H from IDEAL in Hz'),colorbar 
end
save(mydataname,'algoParams', 'outParams','-append');
end

% end
% end
end

%% ---- GRE structural images ----
filenumber = 3;
measfile = files(filenumber).name;
twix = mapVBVD([foldername,measfile]) ;

% 11-D raw data: (Col) (Cha) (Lin) Par Sli (Ave) (Phs) (Eco) Rep Set (Seg)
rawdata = twix{1,end}.image(:,:,:,1,1,1,1,1,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = squeeze(rawdata); % [Nx,coil,Ny]
[Nx, NoCoil, Ny] = size(rawdata); im  = zeros(Nx,Ny,NoCoil);

for nc = 1:NoCoil
    im (:,:,nc) = fft2c(squeeze(rawdata(:,nc,:)));
end
im = squeeze(sqrt(sum(abs(im).^2,3)));
figure,imshow(abs(im),[])
save('Img_Structure.mat','im')

% read dicom image directly
im = dicomread('20240112_LY.MR._.15.1.2024.01.13.14.38.49.408.23864437.dcm');
im = flipud(squeeze(abs(im(:,:,1,1))));
% im = im(25:168,:);
save('Img_Structure.mat','im')
figure,imshow(im,[])

%% overlay images
Sp2Show = 2;
B = abs(outParams.species(Sp2Show).amps);

im = dicomread('F:\CVData\DMI\20240726_HZ\dcm\13428883');
A=rot90(double(im),3);
A=A-min(A(:)); A=A./max(A(:)); A=repmat(A,[1,1,3]);
B = B(97:288,:);

figure,imshow(brighten(A,0.4), []); hold on;
h = imshow(B(:,:) / max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;

roidraw = 0;
if roidraw == 1
roi = images.roi.AssistedFreehand; draw(roi)
maskroi = createMask(roi);
figure,imshow(brighten(A,0.4), []);hold on;
h = imshow(maskroi .* B(:,:) / max(max(B(:,:))), []);
adata = maskroi .* B(:,:) / max(max(B(:,:)));
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;
end

%%
Sp2Show = 2;
B = abs(outParams.species(Sp2Show).amps);A = zeros(size(B));A=im;%A(33:96,:)=im;
C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
figure,subplot(1,4,1),imshow(A,[]),subplot(1,4,2),imshow(B,[]),subplot(1,4,3),imshow(C,[])
% roi = images.roi.AssistedFreehand; draw(roi)
% maskroi = createMask(roi);

for ii = 1:3; B(:,:,ii) = abs(outParams.species(ii).amps);end
A=A-min(A(:)); A=A./max(A(:)); A=repmat(A,[1,1,3]);

subplot(1,4,4), imshow(A, []); hold on;
h = imshow(maskroi .* B(:,:,Sp2Show) / max(max(B(:,:,Sp2Show))), []);
adata = maskroi .* B(:,:,Sp2Show) / max(max(B(:,:,Sp2Show)));
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;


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