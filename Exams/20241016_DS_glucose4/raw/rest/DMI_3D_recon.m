%%  Dixon reconstruction for X-Nuclei multi-echo SSFP
% Jie Xiang 10/16/2024, @Yale MRRC  
% single shot, multiple averages, 3D version

% Output: (1)TE images (2)B0 map in 2H Hz from gre_field_map and IDEAL
% (3)display carrier frequency and TR (4)Recon results w/ and w/o B0 correction
% (5) overlay the reconstructed DMI images with the structural images
% Also can you test, now that the TEs are correct, whether shifting the carrier freq ppmoff influences the recon some???(strange that it did not).

clear
close all
clc

% ---- data path read for data file reading ----
foldername = 'F:\CVData\DMI\20250624_DP_glucose_wbaseLine\raw\';
files=dir([foldername,'*.dat']);
addpath(foldername);

cutksp = 0;

gyro1H = 42.577478518;
gyro2H = 6.535902854;

%% ---- gre field map and display B0 ----
filenumber = 1; %16 in 20231010, 3 in HZ
measfile = files(filenumber).name;
twix1 = mapVBVD([foldername,measfile]) ;

% 11-D raw data: (Col) (Cha) (Lin) Par (Sli) (Ave) (Phs) (Eco) Rep Set (Seg)
% rawdata = twix.image(:,:,:,1,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = twix1{1,end}.image(:,:,:,:,:,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(sum(rawdata,11),6);
rawdata = sum(rawdata,7);%triggered
rawdata = squeeze(rawdata); % [Nx,coil,Ny,Nz,Te]
% rawdata = squeeze(sum(rawdata,4));
% use below in triggered field map
% rawdata = sum(rawdata,7);rawdata = sum(rawdata,4);rawdata = squeeze(rawdata);rawdata = squeeze(rawdata(:,:,:,6,:));

% rawdata = rawdata(65:192,:,33:96,:);
% rawdata = rawdata(49:80,:,25:40,:);
% rawdata = rawdata(33:96,:,17:48,:);
[Nx,NoCoil,Ny,Nz,Nte] = size(rawdata);

im = zeros(Nx,Ny,Nz,NoCoil);
fieldmap = zeros(Nx,Ny,Nz,NoCoil);
for nc = 1:NoCoil
%     rawdata(:,nc,:,1)=imgaussfilt(real(squeeze(rawdata(:,nc,:,1))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,1))));
%     rawdata(:,nc,:,2)=imgaussfilt(real(squeeze(rawdata(:,nc,:,2))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,2))));
fieldmapraw = angle(fftshift(fftn(fftshift(squeeze(rawdata(:,nc,:,:,2)))))./fftshift(fftn(fftshift(squeeze(rawdata(:,nc,:,:,1))))));
fieldmap(:,:,:,nc) = 1000000*((fieldmapraw))./(2*pi*(cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(2))-cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(1))));

im(:,:,:,nc) = abs(fft2c(squeeze(rawdata(:,nc,:,:,1))));
figure(1),
subplot(1,4,1),imshow(abs(fft2c(squeeze(rawdata(:,nc,:,Nz/2,1)))),[])
subplot(1,4,2),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,Nz/2,1)))),[])
subplot(1,4,3),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,Nz/2,2)))),[])
subplot(1,4,4),imshow(squeeze(fieldmap(:,:,Nz/2,nc)),[])
end

im = squeeze(sum(im.^2,4));

imtemp = im;
im(:,:,1:2:end)=imtemp(:,:,7:end);im(:,:,2:2:end)=imtemp(:,:,1:6);% interleaved?
fieldmaptemp = fieldmap;
fieldmap(:,:,1:2:end,:)=fieldmaptemp(:,:,7:end,:);fieldmap(:,:,2:2:end,:)=fieldmaptemp(:,:,1:6,:);% interleaved?

save('Ex1_fieldmap.mat','fieldmap','im')
% load('Ex1_fieldmap.mat')
fieldmap = squeeze(mean(fieldmap,4));
figure(2),subplot(1,4,1),imshow(squeeze(fieldmap(:,:,Nz/2)),[]),title('B0 1H in Hz'),colorbar

% roi = images.roi.AssistedFreehand;
% draw(roi)
% pmask = createMask(roi);
fieldmap = fieldmap.*(gyro2H/gyro1H);%.*pmask;
exoff = 0; fieldmap = fieldmap+exoff;

% fieldmap = imgaussfilt(fieldmap);
figure(2),subplot(1,4,2),imshow(squeeze(fieldmap(:,:,Nz/2)),[]),title('B0 2H in Hz'),colorbar
clc

% fieldmap = imtranslate(fieldmap,[0, 0]);
% fieldmap = imresize(fieldmap,[128,64]);

%% ---- reconstruct selected MESSFP data ----
subsign = 1; % water-dmso or -(water-dmso)
ppmoff=4.8;%+8/18.92;%3.26;%ecarrier frequency water.
wa = 4.8; dmso = 1.3; %dmso2.5 fat1.3 acetate 1.8 glutamate2.3
gluc = 3.8;%metabolite ppm offset
lac=1.3; % not used
use3=1; % 0 only two metabolites
fieldcor = 0; % B0 map correction
reconlist = [2];
upsample = 1; % -1 down-sample, 1 upsample, 0 nothing
fermifilter = 1;% fermi filter

for rep = reconlist%[1,3:11]%length(files)
% read data using mapVBVD
measfile = files(rep).name;
twix2 = mapVBVD([foldername,measfile]); 
disp(['----- Center frequency = ',num2str(twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
disp(['----- TR = ',num2str(twix2.hdr.Protocol.lTR),' -----']) % NOT RIGHT

if fieldcor == 1
fieldmapfinal = fieldmap + twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency.*(gyro2H/gyro1H)-twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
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
for nz = 1:Nz
if fieldcor == 1
    disp('----- w/ field map correction -----')
    ImgRecon = permute(squeeze(ImgAll2(:,nz,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
else
    disp('----- w/o field map correction -----')
    ImgRecon = permute(squeeze(ImgAll(:,nz,:,:)),[2,3,4,5,1]);% x,y,z,coils,TE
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
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nz,'.mat');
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

end

% end
% end
end

%% ---- GRE structural images ----
reconMyselfgre = 0;
if reconMyselfgre == 1
filenumber = 6;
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
im = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790844');
% figure,imshow(rot90(im,3),[]);
% im=rot90(im,3);
im = flipud(im);
figure,imshow(im,[]);
end
%% overlay images
% figure,imshow(cat(2,abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1))),abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:))),[])

rep = 2;fieldcor=0;
isusecine = 0;
if isusecine == 1
    load('im_axial.mat', 'im')
end

for nslice = 1:12
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
load(mydataname,'outParams');

removeroi = 0;
if removeroi == 1
B = abs(outParams.species(3).amps);B = imresize(B,[384,192]); B = B(97:288,:);
figure,imshow(abs(B),[])
roi = images.roi.AssistedFreehand; draw(roi)
maskn = createMask(roi);
maskn = 1-maskn;
end

scaleint = 0;
if scaleint == 1
temp = [abs(outParams.species(1).amps),abs(outParams.species(2).amps),abs(outParams.species(3).amps)];
maxint = max(temp(:));
end


for Sp2Show = 1:3
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
A = zeros(size(B));A=double(squeeze(im(:,:,nslice)));%A(33:96,:)=im;
else
B = B(3*end/8+1:5*end/8,end/4+1:3*end/4);%B = imresize(B,[32,32]);
A=double(squeeze(im(49:80,17:48,nslice)));%A(33:96,:)=im;
end

if removeroi == 1, B = B.*maskn; end


C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
figure(1),subplot(1,4,1),imshow(brighten(A,0.4),[]),subplot(1,4,2),imshow(B,[]),subplot(1,4,3),imshow(C,[])
% roi = images.roi.AssistedFreehand; draw(roi)
% maskroi = createMask(roi);

% for ii = 1:3; Ball(:,:,ii) = abs(outParams.species(ii).amps);end
A=A-min(A(:)); A=A./max(A(:)); 
A=repmat(A,[1,1,3]);

subplot(1,4,4), imshow(brighten(A,0.4), []); hold on;
% h = imshow(maskroi .* B(:,:) / max(max(B(:,:))), []);
% adata = maskroi .* B(:,:) / max(max(B(:,:)));

if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;

figure(nslice+1),subplot(1,3,Sp2Show),imshow(brighten(A,0.5), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;

end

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
end

%% overlay display correction
nslice = 6;
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
load(mydataname,'outParams');

Sp2Show = 3;threshold = 0.15;
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
A = zeros(size(B));A=double(squeeze(im(:,:,nslice)));%A(33:96,:)=im;
else
B = B(3*end/8+1:5*end/8,end/4+1:3*end/4);%B = imresize(B,[32,32]);
A=double(squeeze(im(49:80,17:48,nslice)));%A(33:96,:)=im;
end
B = B(:,:)/ max(max(B(:,:)));
A=A-min(A(:)); A=A./max(A(:)); 
A=repmat(A,[1,1,3]);
figure,plot(B(:));B(B>threshold)=threshold;
figure(nslice+1),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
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