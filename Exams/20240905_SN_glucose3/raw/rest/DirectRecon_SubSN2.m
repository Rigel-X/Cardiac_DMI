%% read rawdata
clear
close all
clc

% ---- data path read for data file reading ----
foldername = 'F:\CVData\DMI\20240905_SN_glucose3\raw\';
files=dir([foldername,'*.dat']);
addpath(foldername);

ReconDataNum = 4;% 3,4,9
upsample = 1; % -1 down-sample, 1 upsample, 0 nothing
fermifilter = 1;% fermi filter

gyro1H = 42.577478518;
gyro2H = 6.535902854;

% ---- gre field map and display B0 ----
Mapfilenumber = 1; %16 in 20231010, 3 in HZ
measfile = files(Mapfilenumber).name;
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

% rawdata = rawdata(49:80,:,25:40,:);
if upsample == 0
    rawdata = rawdata(33:96,:,17:48,:);
end
[Nx,NoCoil,Ny,Nte] = size(rawdata);

fieldmap = zeros(Nx,Ny,NoCoil);
for nc = 1:size(rawdata,2)
    %     rawdata(:,nc,:,1)=imgaussfilt(real(squeeze(rawdata(:,nc,:,1))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,1))));
    %     rawdata(:,nc,:,2)=imgaussfilt(real(squeeze(rawdata(:,nc,:,2))))+1i.*imgaussfilt(imag(squeeze(rawdata(:,nc,:,2))));
    fieldmapraw = angle(fft2c(squeeze(rawdata(:,nc,:,2)))./fft2c(squeeze(rawdata(:,nc,:,1))));
    fieldmap(:,:,nc) = 1000000*((fieldmapraw))./(2*pi*(cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(2))-cell2mat(twix1{1,end}.hdr.MeasYaps.alTE(1))));
    
    figure(1),
    subplot(1,4,1),imshow(abs(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
    subplot(1,4,2),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,1)))),[])
    subplot(1,4,3),imshow(angle(fft2c(squeeze(rawdata(:,nc,:,2)))),[])
    subplot(1,4,4),imshow(squeeze(fieldmap(:,:,nc)),[])
end

% save('Ex1_fieldmap.mat','fieldmap')
% load('Ex1_fieldmap.mat')
fieldmap = squeeze(mean(fieldmap,3));
figure(2),subplot(1,3,1),imshow(fieldmap,[]),title('B0 1H in Hz'),colorbar,colormap('jet')

absfieldmap = fieldmap + twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
figure(2),subplot(1,3,2),imshow(absfieldmap,[]),title('absolute B0 1H in Hz'),colorbar,colormap('jet')


% ---- mapVBVD selected MESSFP data ----
% read data using mapVBVD
measfile = files(ReconDataNum).name;
twix2 = mapVBVD([foldername,measfile]);
disp(['----- Center frequency = ',num2str(twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency),' -----'])
disp(['----- TR = ',num2str(twix2.hdr.Protocol.lTR),' -----']) % NOT RIGHT
for i = 3:100, close(figure(i)),end
% 11-D raw data: (Col) (Cha) (Lin) (Sli) Par (Ave) (Phs) (Eco) Rep Set (Seg)
rawdata = twix2.image(:,:,:,:,1,:,:,:,1,1,:,1,1,1,1,1); size(rawdata)
rawdata = sum(rawdata,11); rawdata = squeeze(rawdata);

[Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
if size(rawdata,5) == 1
    rawdata = permute(rawdata,[1,2,3,5,4]);
    [Nx, Ny, NoAverage,NoPhase,NoEcho] = size(rawdata);
end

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
        for nphases = 1:NoPhase
            for naverages = 1:NoAverage
                rawdata(:,:,naverages,nphases,ntes)=rawdata(:,:,naverages,nphases,ntes).*fermi;
            end
        end
    end
    figure,subplot(1,5,1),imshow(fermi,[]);
    subplot(1,5,2),imshow(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
    subplot(1,5,4),imshow(fermi.*squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3))),[]);
    subplot(1,5,3),imshow(fft2c(squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
    subplot(1,5,5),imshow(fft2c(fermi.*squeeze(abs(sum(sum(rawdata(:,:,:,:,1),4),3)))),[]);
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

ImgRecon = squeeze(sum(ImgRecon,3));% add phases together

ImgRecon = squeeze(sum(ImgRecon,1));
if size(ImgRecon,4) == 1
    ImgRecon = permute(ImgRecon,[1,4,2,3]); % -> [Te, phase, Nx, Ny]
end

% ImgRecon = sum(ImgRecon,2);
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
TEs = cell2mat(twix2.hdr.MeasYaps.alTE(1:NoEcho));
TEsu=TEs(1:NTEu);

% x=squeeze(abs(ImgAll(1,1,:,:)));x1=x.*masks;x2=x.*maskn;
% SNR = mean(mean(x1(:)))/std(x2(:))

% roi = images.roi.AssistedFreehand;
% draw(roi)
% pmask = createMask(roi);
fieldmap = fieldmap.*(gyro2H/gyro1H);%.*pmask;
fieldmap = fieldmap + twix1{1,end}.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency.*(gyro2H/gyro1H)-twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency;
% fieldmap = imgaussfilt(fieldmap);
figure(2),subplot(1,3,3),imshow(fieldmap,[]),title('B0 2H in Hz'),colorbar,colormap('jet')
fieldmap = imtranslate(fieldmap,[0, 0]);
% fieldmap = imresize(fieldmap,[128,64]);

% figure(3),imshow(abs(squeeze(ImgAll(1,1,:,:))),[])
ImgAll2 = ImgAll;
for nechos = 1:NoEcho
    ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*fieldmap*TEsu(nechos)/1000000);
end

% Run the simulation first, for ssfp responce profile
% F:\CVCoding\Dixon_messfp\Simulation\DirectRecon_simu.m

% used for simulation, real values may be different
lac_sim = 1.3; gluc_simu = 3.8; wa_simu = 4.8; %lac_sim = 1.3; glx_sim = 2.3;
off_simu = 4.8;

% -------------------------------- simulate SSFP signal -------------------------------------
% initialize
B0=18.92/6.536; % Vida is not 3T
gamma=6.536;%19.6/3; %gamma_proton = 4257.608; gamma_deuterium = 653.569;
freq0=gamma*B0; % Deuterium frequency in MHz Mhz/T
off=-off_simu*freq0;% this is the global offset frequency in ppm

% ppm reference https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5669347/
freq1=lac_sim*freq0+off; % lactate, 2.3 for glutamate
freq2=gluc_simu*freq0+off; % glucose
freq3=wa_simu*freq0+off; % water deuterated

% range of frequencies to study
f1=-80;% startfreq
f2=80;% end freq

%these are estimates  from 7T
% T1_1=297; T2_1=61;% lactate
% % T1_2=; T2_2=;% DMSO
% T1_3=64; T2_3=32; %glucose
% T1_4=320; T2_4=12;%water

%these are from table
T1_1=300; T2_1=70;% lactate
% T1_2=; T2_2=;% DMSO
T1_3=67; T2_3=42; %glucose
T1_4=346; T2_4=26;%water
T1_5=139; T2_5=43; % Glx 

%TR and FLIp angle
TR=twix2.hdr.Protocol.lTR/11/1000;%32.29;
alpha=60*pi/180;

%species 1: lactate
T11=T1_5;T21=T2_5;
E1=exp(-TR/T11); E2=exp(-TR/T21);
a=-(1-E1)*E2*sin(alpha);  b=(1-E1)*sin(alpha); c=E2*(E1-1)*(1+cos(alpha)); d=1-E1*cos(alpha)-(E1-cos(alpha))*E2*E2;

j=1;
for freq=f1:0.1:f2%hz
    phi=2*pi*(-freq+freq1)*TR*.001;
    %Mssxy(j)=((-1*(1-E1)*(E2*exp(i*phi))*sin(alpha))+1-E1*sin(alpha))./(E2*(E1-1)*(1+cos(alpha))*cos(phi) +...
    % (1-E1*cos(alpha)-(E1-cos(alpha))*E2*E2))
    Mssxyl(j)=exp(1i*(phi/2+pi/2))*(a*exp(-1i*phi)+b)./(c*cos(phi)+d);
%     Mxyss(j)=((1-E1)*sin(alpha))/(1-(E1-E2)*cos(alpha) -E1*E2);
    % phidd(j)=360*(freq)*TR*.001;
    freqi(j)=freq;
    j=j+1;
end
figure(5),
plot(freqi,abs(Mssxyl),'go');hold on
% plot(freqi,Mxyss,'g*');
figure(6),
plot(freqi,angle(Mssxyl),'go');hold on

%species 2: glucose
T12=T1_3; T22=T2_3;
E1=exp(-TR/T12); E2=exp(-TR/T22);
a=-(1-E1)*E2*sin(alpha);  b=(1-E1)*sin(alpha); c=E2*(E1-1)*(1+cos(alpha)); d=1-E1*cos(alpha)-(E1-cos(alpha))*E2*E2;
j=1;
for freq=f1:0.1:f2%hz
    phi=2*pi*(-freq+freq2)*TR*.001+pi;
    Mssxyg(j)=exp(1i*(phi/2+pi/2))*(a*exp(-1i*phi)+b)./(c*cos(phi)+d);
%     Mxyss(j)=((1-E1)*sin(alpha))/(1-(E1-E2)*cos(alpha) -E1*E2);
    % phidd(j)=360*(freq)*TR*.001;
    freqi(j)=freq;
    j=j+1;
end
figure(5),
plot(freqi,abs(Mssxyg),'ro');hold on
% plot(freqi,Mxyss,'r*');
figure(6),
plot(freqi,angle(Mssxyg),'ro');hold on% somehow there is a pi/2 error ...

%species 3: water
T13=T1_4; T23=T2_4;
E1=exp(-TR/T13); E2=exp(-TR/T23);
a=-(1-E1)*E2*sin(alpha);  b=(1-E1)*sin(alpha); c=E2*(E1-1)*(1+cos(alpha)); d=1-E1*cos(alpha)-(E1-cos(alpha))*E2*E2;
j=1;
for freq=f1:0.1:f2%hz
    phi=2*pi*(-freq+freq3)*TR*.001+pi;
    Mssxyw(j)=exp(1i*(phi/2+pi/2))*(1-E1)*(1-E2*exp(-1i*phi))*sin(alpha)/(c*cos(phi)+d);%-(a*exp(-i*phi)+b)./(c*cos(phi)+d);
%     Mxyss(j)=((1-E1)*sin(alpha))/(1-(E1-E2)*cos(alpha) -E1*E2);
    freqi(j)=freq;
    % phidd(j)=360*(freq)*TR*.001;
    j=j+1;
end
figure(5),
plot(freqi,abs(Mssxyw),'ko');hold on
% plot(freqi,Mxyss,'k*');
legend ('lactate','glucose','water','');
xlabel('frequency')
ylabel('signal');
figure(6),
plot(freqi,angle(Mssxyw),'ko');hold on
legend ('lactate','glucose','water');
xlabel('frequency')
ylabel('signal');

% --------------------------------- reconstruct selected MESSFP data -----------------------------------
CenterFreq = 0;
NTEs=5;
% TEs=[4.29, 10.51, 16.73, 22.95, 29.17]; %ms
ssfpresp = [Mssxyl(10*f2+10*CenterFreq),Mssxyg(10*f2+10*CenterFreq),Mssxyw(10*f2+10*CenterFreq)];

%% manual adjustment
ExtraHz = -8;
for nechos = 1:NoEcho
    ImgAll2(nechos,1,:,:)=squeeze(ImgAll(nechos,1,:,:)).*exp(-1i*2*pi*ExtraHz*TEsu(nechos)/1000000).*exp(-1i*2*pi*fieldmap*TEsu(nechos)/1000000);
end
%% direct recon
% three frequencies of three species (glucose/water/lactate)
lac=1.3; gluc=3.8; wa=4.8;
freq0=twix2.hdr.MeasYaps.sTXSPEC.asNucleusInfo{1, 1}.lFrequency/1000000; %center frequency;
ppmoff = 4.8;
CFmatrix=[lac, gluc, wa]-ppmoff;
CFmatrix = CFmatrix.*freq0;

% TEs=[4.29, 10.51, 16.73, 22.95, 29.17]; %ms
TEs = TEsu/1000;

for ss=1:3%for each species
    CF1=CFmatrix(ss);
    for pp=1:NTEu %for each TE
        %wei=wei*exp(-i*(phasematrixx(pp)));
        %         weights(pp,ss)=exp(1i*2*pi*TEs(pp)*.001*CF1);%.*ssfpresp(ss); % account for receiver phase.
        weights(pp,ss)=exp(1i*2*pi*(TEs(pp)-TEs(3))*.001*CF1).*ssfpresp(ss); % account for receiver phase.
    end
end

winv = pinv(weights); % direct pseudo-inverse
winv2 = pinv(transpose(weights)*weights+0.*eye(3))*transpose(weights); % regularized least square, x=(A^TA+?I)^(?1)A^Tb

%signal(x,y)=results(x,y)*weight(x,Y);

% signal (measured) is 1 x NTes.
%results=1 x 3 (the amplitudes of each metabolite)
%weight= 3 x 5  (related to the phase accmulation for each metabolite at each te).

%imageTEnoB0--images with B0 removed at each TE.
%load these.
removeB0 = 1;
if removeB0 == 0
    imageTEnoB0 = squeeze(permute(ImgAll,[3,4,1,2]));
else
    imageTEnoB0 = squeeze(permute(ImgAll2,[3,4,1,2]));
end
clear result; clear water;clear glucose;clear lactate;
[Nx,Ny,dum]=size(imageTEnoB0);
for xx=1:Nx
    for yy=1:Ny
        signalin= squeeze(imageTEnoB0(round(xx),round(yy),:));
        %         result =conj(winv*signalin); % trying to invert the matrix...moore penrose pseudo inverse
        result =winv*signalin;
        water(xx,yy)=abs(result(3));
        glucose(xx,yy)=abs(result(2));
        lactate(xx,yy)=abs(result(1));
    end
end
% water=fliplr(water);
% lactate=fliplr(lactate);
% glucose=fliplr(glucose);
maxw=max(max(water));
maxg=max(max(glucose));
maxl=max(max(lactate));
maxall=max([maxl,maxw,maxg]);
% figure; subplot(1,3,1); imagesc(water);title(sprintf('%s%d','water cf=',CFmatrix(3)));axis equal;axis off;axis tight; subplot(1,3,2); axis off;
% imagesc(lactate); axis equal;axis tight; title('lactate');axis off;subplot(1,3,3);imagesc(glucose);axis equal;axis tight;title('glucose');axis off;
figure,imagesc(cat(2,water(Nx/4+10:3*Nx/4,:),lactate(Nx/4+10:3*Nx/4,:),glucose(Nx/4+10:3*Nx/4,:))),axis equal,axis tight,axis off
% pause(2);% testing
%
outParams.species(1).amps=water;
outParams.species(2).amps=glucose;
outParams.species(3).amps=lactate;
%
% save(['directrecon_',num2str(ReconDataNum)], 'outParams');

%% overlay images
close all
% figure,imshow(cat(2,abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1))),abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:))),[])
load('im_perp.mat', 'im')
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
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
if removeroi == 1, B = B.*maskn; end

A = zeros(size(B));A=double(im);%A(33:96,:)=im;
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

figure(2),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end

if Sp2Show == 1
    title('water')
elseif Sp2Show == 2
    title('glucose')
elseif Sp2Show == 3
    title('lactate')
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

%% overlay display correction
Sp2Show = 2;threshold = 0.2;
B = abs(outParams.species(Sp2Show).amps);
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
B = B(:,:)/ max(max(B(:,:)));
figure,plot(B(:));B(B>threshold)=threshold;
figure(2),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;






%% overlay together

isusecine = 1;
if isusecine == 1
    load('im_perp.mat', 'im')
end

scaleint = 1;
if scaleint == 1
temp = [abs(outParams.species(1).amps),abs(outParams.species(2).amps),abs(outParams.species(3).amps)];
maxint_i = max(temp(:));
maxint = 0.4*maxint_i;
end

for Sp2Show = 1:3
B = abs(outParams.species(Sp2Show).amps);

if scaleint == 1
    B(B>maxint) = maxint_i;
end

if upsample == 0
    B = imresize(B,2);
elseif upsample == -1
    B = imresize(B,4);
end
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end
if removeroi == 1, B = B.*maskn; end

A = zeros(size(B));A=double(im);%A(33:96,:)=im;
C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
if scaleint == 1
    C = imfuse(A/max(max(A)),B/maxint,'ColorChannels',[1 2 0]);
end
figure(21),subplot(1,4,1),imshow(brighten(A,0.4),[]),subplot(1,4,2),imshow(B,[]),subplot(1,4,3),imshow(C,[])
% roi = images.roi.AssistedFreehand; draw(roi)
% maskroi = createMask(roi);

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

figure(22),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,1]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;

end
