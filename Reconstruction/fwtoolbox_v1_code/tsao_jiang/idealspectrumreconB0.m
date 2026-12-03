

addBrukerPaths;

% Determine base directory (location of this script)
baseDir = fileparts(mfilename('fullpath'));

% Specify location of test data (5 slices of a kiwi).
pathTestData = fullfile(baseDir,['TestData', filesep, '2', filesep ,'pdata', filesep, '1']);




%% ==== Importing rawData =================================================
%pathTestData='G:\DMIdata\20200227_162548_dp200227_Dphantomb_1_1\51\'
close all; 
clear all;
pathTestData='E:\papersandCode\dana\2H_May27scans\20200527_170302_dp200527b_1_1\19\pdata\1\dicom\MRIm1.dcm'  %54
%pathTestData='E:\papersandCode\2H\54\pdata\1\dicom\MRIm1.dcm'  %54

series=25; %phantom june 14 mge
ssfp=0;
pathTestDir='E:\papersandCode\PhantomStudies_data\june15\' 

pathTestDir='E:\papersandCode\PhantomStudies_data\June72020\1\'
series=5;
pathTestDir='E:\papersandCode\PhantomStudies_data\KPC2H\KPC2H\'
series=12;
ssfp=1;


pathTestDir='C:\Users\Dana Peters\Documents\\papersandCode\PhantomStudies_data\dana200723\dana200723\'
series=7;
ssfp=1;

%%
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200806_151543_sm200805b_1_1\'
series=23;
ssfp=1;
%8 12 18 23;
series=24;
ssfp=0
%9 13 19 24 ME GRE
%%

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_095234_sm200824b_1_1\'
series=16;
ssfp=0
%37 46 gre me set 2
%36 45 49 me fisp set2


%4 7 15 22 me fisp set 1
%13 16 mgre set 1

%% aug 13 set 1
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_101915_sm200813b_1_1\';
ssfp=1;
series=15
%csiFidScanIndex=[6 10 15]% me fisp set 1
%csiFidScanIndex=[7 11 16 22]% me gre set 1
%%
%august20 set 1
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_094833_sm200820b_1_1\';
ssfp=1;
series=6


%csiFidScanIndex=[6 8 17 26]% me fisp set 1  6 pre injection
%csiFidScanIndex=[9 18 27]% me gre set 1
%% aug 20 set 3
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_094833_sm200820b_1_1\';
ssfp=0;
series=68
%csiFidScanIndex=[58 67 73]% me fisp set 3 all post injection
%csiFidScanIndex=[68]% me gre set 3
%%
%late august set 3
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\2H\'
csiFidScanIndex=[63,76]%8x 8 no pre
%csiFidScanIndex=[77]%32x 8 no pre
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\anatomy\';
anatomyScanIndex=20
anatomySliceIndex=9;
serieslist=[64 66 85]% me fisp
series=66;
anatomySliceIndex=9;
%serieslist=[73 74 75]% me fisp varying fa
ssfp=1;
%serieslist=[67,68, 83, 84]% two pairs of me gre varying TR?flip?
%%


pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\'
ssfp=1;
serieslist=[42 43 44 45 46 47 48 49 50 52 53 54 55 56 57 58 59 60 61 62 63 64 65 66]
% phantom 3 tubes

%serieslist=[61 62 63 64 65 66]
series=58;
% 2 sticks inside glucose
% 1 stick inside water
% no stick inside lactate
% 
% 3 1H anatomy
% 6 B0 map
% 
% 33-40 MGE series
% 42-66 ME FISP varying TR
% 67-81 ME FISP varying FA
% 82-85 lcFISP


anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\'
anatomyScanIndex=3
anatomySliceIndex=8;

%%
% pathTestDir='E:\papersandCode\PhantomStudies_data\May272020\2H_May27scans\20200527_170302_dp200527b_1_1\'
% 
% series=21;
% ssfp=1;



% pathTestDir='E:\papersandCode\PhantomStudies_data\May62020\2H\'
% series=54;
% ssfp=1;

zerofill=1;
% pathTestDir='E:\papersandCode\PhantomStudies_data\dana200723\dana200723\'
% series=21;
% ssfp=1;

%pathTestData='E:\papersandCode\PhantomStudies_data\june15\39\pdata\1\dicom\MRIm1.dcm' 
%in vivo
% pathTestDir='E:\papersandCode\PhantomStudies_data\june15\41\'
pathTestData=sprintf('%s%d%s',pathTestDir,series,'\pdata\1\dicom\MRIm1.dcm')
display(['- Importing raw data from ' pathTestData]);

% Create a RawDataObject, importing the test data
rawObj1 = RawDataObject(pathTestData);
if ssfp==1
NTEs=length(rawObj1.Method.DelayArrayForTE);
TEs= rawObj1.Method.DelayArrayForTE; 
else
 
TEs=rawObj1.Acqp.ACQ_echo_time;%
NTEs=length (TEs);
end

%Delta (glucwater=0.9ppm 
%2.75  ppm for acetone /water
Nxxb= rawObj1.Acqp.ACQ_size(1)/2;
Nyb=rawObj1.Acqp.ACQ_size(2);
if (zerofill==1)
    Nxx=2*Nxxb;
    Ny=2*Nyb;
    pady=Ny/4;
    padx=Nxx/4;
else
        Nxx=Nxxb;
    Ny=Nyb;
    pady=0;
    padx=0;
end

   rawObj1.Method.PVM_DigSw  %bw
    rawObj1.Method.PVM_EffSWh;
imagesc((abs(squeeze((rawObj1.data{1})))));
figure;

data2=zeros(Nxx,Nxx);
%for merging with anatomy;  
PVM_SPackArrReadOrient=rawObj1.Method.PVM_SPackArrReadOrient;
PVM_SPackArrSliceOrient=rawObj1.Method.PVM_SPackArrSliceOrient;
   % quantities of interest

disp(rawObj1.Method.PVM_ScanTime)
    disp(rawObj1.Method.PVM_Fov) 
    disp(rawObj1.Method.PVM_Matrix)
    disp(rawObj1.Method.PVM_SliceThick)
 disp(rawObj1.Method.PVM_RepetitionTime)

%TEs= rawObj1.Method.DelayArrayForTE;  % these are not the TEs!
%TEs=rawObj1.Acqp.ACQ_echo_time;
 %TEs=[1.2800    3.3400    5.4000    7.4600    9.5200] 
 
 %TEs=[2.05 3.77 5.41 7.12 8.86 10.46 12.06] %s53/54--assumed 
 %TEs=[2.20    5.1    8.0    11.0    13.90] %s53/54--measured
 %TEs=[2.2 3.7 5.2]; %51--measured..
 %TEs=[1.74,3.77,5.85,7.88, 9.96] %series 48 measured
 %TEs=rawObj1.Acqp.ACQ_echo_time;
%TEs=[1, 2.6, 4.2];%51
%TEs=[1.5 3.4 5.3];%52
% DTE=2.06
% % 
% ii=[0:1:NTEs-1];
% TEs=ii*DTE+1.28;
%  %1.24 2.88 4.52  this is for 49 three echoes
% DTE=1.62
% TEs=ii*DTE+1.24;
imageTE=zeros(Nxx,Nxx,NTEs);
fp1=figure;
fp2=figure;
downsample=0;
p1=1;
p2=32;
hnw=2;
for p=1:Nxxb,
    wl(Nxxb-p+1)=1/(1+exp((p-p2)/hnw)) -1/(1+exp((p-p1)/hnw));
end
plot(wl);

wll=repmat(wl,Nxxb,1).*repmat(transpose(wl),1,Nxxb);
fermifilter=1;
for te=1:NTEs,
    
    data=squeeze(rawObj1.data{1}(1,:,te:NTEs:end));
    if fermifilter==1
        data=data.*wll;
    end
    if downsample==1
       data(1:10,:)=0;
        data(27:32,:)=0;
          %data(:,1:Nxxb/4)=0;
        %data(:,3*Nxxb/4+1:Nxxb)=0;
    end
    if (1)%(Ny<Nxx) %zerofile
         datnew=zeros(Nxx,Nxx);
            datnew1=zeros(Nxx,Nxx);
         datnew1(padx+1:Nxx-2-padx,pady+1:Nxx-pady)=data(2:Nxxb-1,:);
         size(datnew1)
         datnew=wshift('2d',datnew1,[2,1]);% did this to center the spectrum.
        
      % imagesc(log(abs(squeeze(datnew))));pause(0.5);
    end
    te
   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
   
   if te<7
figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));

   end
end

% fliplr for images and rot90 for anatomy needed.
%%

figure;imagesc(abs(squeeze(imageTE(:,:,1))))
mask=roipoly;

midte=floor(NTEs/2)+1;
freqmap1=zeros(Nxx,Nxx);
% for ii=1:Nxx,
%     for jj=1:Nxx,
%         if (mask(ii,jj)==1)
%        ydata=transpose(squeeze(imageTE(ii,jj,:)));
%    
%        xdata=(TEs-TEs(midte))*.001;
% 
%       [ a , newsig ] =vaTEB0( ydata,xdata)
%      freqmap1(ii,jj)=a(1);
%         end
%     end
% end
% figure; imagesc(freqmap1);
% these two approaches are similar which is better?? probably the fit?
dwu1=freqmap1*0.001*(TEs(2)-TEs(1))*2*pi; 

   im2=imageTE(:,:,2);
    im1= imageTE(:,:,1);
 im3=im2./im1;
 dwu=angle(im3);%

 dwunew=dwu/((2*pi)*.001*(TEs(2)-TEs(1)));
 figure;
 imagesc(dwunew);title('freqmap');
 save lateaugphasemapset3 dwu;
 %save phasemapperTEaug20set1a dwu1; 
 % save phasemapperTEaug20set1b dwu; 
 %%
 load phasemapperTEaug20set1b; %remove dominant frequency, as tehe b0 map...
 i=sqrt(-1);
midte=floor(NTEs/2)+1;
figure;
for te=1:NTEs,
    te1=te-midte %for five TEs
   imageTE(:,:,te)=imageTE(:,:,te).*exp(-i*(te1*dwu));
end
   for te=1:NTEs-1,
   freqim= angle(imageTE(:,:,te)./imageTE(:,:,te+1))/(2*pi*.001*(TEs(2)-TEs(3)));
   subplot(2,2,te);hold on; imagesc(freqim);
   end
   
   %%
   %%%anatomy scan
dataFullPath='';
anatomyFidFullPath=[dataFullPath,anatomyScanFolder,num2str(anatomyScanIndex),'/fid'];
anatomy2dSeqFullPath=[dataFullPath,anatomyScanFolder,num2str(anatomyScanIndex),'/pdata/1/2dseq'];
read_param_bruker();
PVM_SPackArrSliceOrient_anat=read_param_bruker('PVM_SPackArrSliceOrient',anatomyFidFullPath);
PVM_SPackArrReadOrient_anat=read_param_bruker('PVM_SPackArrReadOrient',anatomyFidFullPath);
disp('-Anatomy data-----------------------------------------------------------------');
disp(['Scan path=',anatomy2dSeqFullPath]);
disp(['PVM_SPackArrSliceOrient=',PVM_SPackArrSliceOrient_anat]);
disp(['PVM_SPackArrReadOrient=',PVM_SPackArrReadOrient_anat]);
img_anat=read_2dseq_bruker([dataFullPath,anatomyScanFolder],anatomyScanIndex,1,0,0,0);
%select slice of interest
img_anat_slice=img_anat(:,:,anatomySliceIndex);
figure; for i=3:14, imagesc(rot90(squeeze(img_anat(:,:,i)),-1));title(sprintf('ind %d',i));
    img_anat_rot(:,:,i)=rot90(squeeze(img_anat(:,:,i)),-1);  pause(1); zoom(2); end
       % Create a new montage containing only the first 9 images.
 maxval=max(max(max(img_anat_rot)));
  montage(img_anat_rot/(0.6*maxval));
    
%mip
% [Nx,Ny,dum]=size(img_anat);
% for kk=1:Nx,
%     for jj=1:Ny
%         mip(kk,jj)=mean(img_anat(kk,jj,[5:10,17:18]));
%     end
% end
% %imagesc(mip);
%check for orientation problem (not all cases listed!)
if(~strcmp(PVM_SPackArrSliceOrient,PVM_SPackArrSliceOrient_anat) || ~strcmp(PVM_SPackArrReadOrient,PVM_SPackArrReadOrient_anat))
    warning('* Anatomy and CSI images were not acquired with the same orientation! See PVM_SPackArrSliceOrient and PVM_SPackArrReadOrient parameters! Checking if we can fix this...')
    if(      strcmp(PVM_SPackArrSliceOrient_anat,'coronal') && ...
            strcmp(PVM_SPackArrSliceOrient,'coronal') && ...
            strcmp(PVM_SPackArrReadOrient_anat,'h_f') && ...
            strcmp(PVM_SPackArrReadOrient,'l_r'))
        %rotate anatomy
        img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')
    else
       warning('* Anatomy and CSI images were not acquired with the same orientation! See PVM_SPackArrSliceOrient and PVM_SPackArrReadOrient parameters! Checking if we can fix this...')
    end
end

%%
normalizeQuantificationMaps=1;% peak signal for each metabolite normalized to 1, 
%2 peak for all frames/metabolites normalized to 1

%nostick, 2 stick, one stick


clear peakArea2;


outlist=serieslist;


nTimes=length(outlist);
% for
%     load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
 load(sprintf('%s%d%s','outparams',outlist(1),'.mat'));
 waterpeakbaseline=1; %glucose, its swapped
 clear peakAreaHD0
 
peakAreaHD0(:,:)=abs(squeeze( outParams.species(waterpeakbaseline).amps)); %water


[Nxx,Nyy,dum]=size(peakAreaHD0);
nVoxels2=Nxx;

if normalizeQuantificationMaps==4
        C10=max(peakAreaHD0(:)); %max for current water...
        
        calibrationfactor=(10/C10)*[1,1/(2*5.7),1/(2*2.8)]; %mmol%
             % water glucose lactate for ssfp
       else 
           calibrationfactor=[1,1,1];
       end
%max for this dataset (normalization)
waterlist=[1 1 1 1 1];
gluclist=[2,2,2,2, 2]
lactlist=[3 3 3  3 3]
%waterlist=[2  1 1 1 1]% reararnage in needed...
%gluclist=[1,2,2,2,2]
%lactlist=[3,3,3,3,3]
if (normalizeQuantificationMaps==2 || normalizeQuantificationMaps==1)
  for tt=1:nTimes
        for ii=1:3,
        
             if ii==1
            kii=waterlist(tt);
        end
         if ii==2
            kii=gluclist(tt);
         end
         if ii==3
            kii=lactlist(tt);
        end
        clear outParams;
        load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
        imagexx=outParams.species(kii).amps;
        allspecies(tt,ii,:,:)=imagexx;
maxoo(tt,ii)=max(max(abs(imagexx)));
        end
  end
end
if (normalizeQuantificationMaps==2)
  maxforalltime=max(maxoo(:));
  calibrationfactor=(1/maxforalltime)*[1 1 1];
end
  if (normalizeQuantificationMaps==1)
  maxforalltime=max(maxoo(:));
  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);

 img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')

        
        
         
       

       
   

    

% for tt=1:nTimes,
%     load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
        
   %  Needs to be refined.  in terms of shifts for both 
   %  anatomy and 
   nSlices=1;
NR=nTimes;

nVoxelsQuantificationMaps=Nxx;
label={'water', 'glucose', 'lactate'};
 
 maxForAll=1;
 
 for ii=1:3,

for s=1:nSlices
    %read anatomic image
   % protonImg=img_anat_slice;
    protonImg=flipud(img_anat_slice); % fix orientatin for display
    %making it really square
    nVoxelsProtonImg=size(protonImg,1);
    %protonImg=imresize(protonImg,[nVoxelsProtonImg nVoxelsProtonImg]);
    protonImg=imresize_notoolbox(protonImg,nVoxelsProtonImg/nVoxelsProtonImg(1),'cubic');
    %normalize it and convert it to a full rgb vector
    protonImg=protonImg-min(protonImg(:));
    protonImg=protonImg./(.50*max(protonImg(:)));%can add scale factor here
    protonImg=repmat(protonImg,[1,1,3]);
    %max for this slice (normalization)
    maxForThisSlice=1;%max(squeeze(peakArea2(s,:)));
 clear carbonImgs
    for r=1:nTimes
        %normalize the carbon image
        %0=do nothing
        %1=normalize - repetitions (at least one red voxel on each repetitions)
        %2=normalize - slices (at least one red voxel for each slice)
        %3=normalize - all the data (at least one red voxel)
        clear outParams;
        load(sprintf('%s%d%s','outparams',outlist(r),'.mat'));
        kii=ii; %deal with swaps!!
        if ii==1
            kii=waterlist(r);
        end
         if ii==2
            kii=gluclist(r);
         end
         if ii==3
            kii=lactlist(r);
        end
%         if ii==1 %me fisp terrible swaps.
%             kii=3;
%         elseif ii==2;
%             kii=1;
%         elseif ii==3
%             kii=2;
%         end
%         if r==1 &&ii==1
%             kii=2;
%         end
%           if r==1 &&ii==2
%         kii=1;
%           end
        peakArea2(:,:)=abs(squeeze( outParams.species(kii).amps))*calibrationfactor(ii); %water
   


        switch(normalizeQuantificationMaps)
            case 0
                carbonImg=squeeze(peakArea2);
                   case 1
                carbonImg=squeeze(peakArea2);
               
               
            case 2
                carbonImg=squeeze(peakArea2)/maxForAll;
                
              case 4
                carbonImg=squeeze(peakArea2)/maxForAll;
        end
        
        %no negative value (!)
        carbonImg=flipud(carbonImg); % fix for display
        carbonImg(carbonImg<0)=0;
        %resize to proton image size without smoothing effect
        %carbonImg=imresize(carbonImg,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');
        %carbonImgRaw=imresize(carbonImgRaw,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');
        carbonImg=imresize_notoolbox(carbonImg,nVoxelsProtonImg/nVoxelsQuantificationMaps,'nearest');
       %store
      
        protonImgs(s,:,:,r,:)=protonImg;
        carbonImgs(s,:,:,r)=carbonImg;
        


end
end
    %spatial shift calculation for 13C/1H overlaying
shiftXY=-0.5*nVoxelsProtonImg/Nxx;
%shiftXY=-0.5*nVoxelsProtonImg/Nxx;%neg without flipud for disaply
%shiftXY=0; %WARNING SET THIS TO 0!!! DANA!!!
%shiftxy was changed below  in SIGN (for x andy) to accomodate for flipud of the images...
fp=figure;
imagesc(reshape(permute(protonImgs,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR,3]));
hold on;
h=imagesc((1:(nVoxelsProtonImg*NR))+shiftXY,(1:(nSlices*nVoxelsProtonImg))-shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));
hold off
adata=reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]);
set(h,'AlphaData',adata);
axis equal;axis tight;
axis off; colormap jet; 
colorbar;
title(sprintf('%s%s%s%d%s%d','Anatomic overlay for',label{ii},'scale (mMol)=',maxForAll, 'time', nTimes));
Npp=nVoxelsProtonImg;
end
% 
% switch(ii)
%     case 1
% allwater(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
% 
%     case 2
% allglucose(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
%  case 3 
% 
%  alllactate(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
% end
%  
   
    %%
 load dwunewTubesH2.mat; %remove dominant frequency, as tehe b0 map...
 %load dwunewlateaugset3H2.mat;
 %dwuimage=fliplr(dwuimage);% seems best based on the position of kidney and bladder
 %dwunewH2=fliplr(dwunewH2);
% load lateaugphasemapset3;
figure;subplot(1,2,1);
imagesc(abs(imageTE(:,:,1)));  mask=roipoly();subplot(1,2,2); imagesc(abs(dwuimage));
figure;
grayim=(abs(imageTE(:,:,1)))/max(max(max(abs(imageTE(:,:,1)))));
colorim=[1*grayim+abs(dwuimage)/max(max(abs(dwuimage)))]; 

imagesc(colorim);title('fused b0 anatomy and 2H');
%%

 figure;imagesc(dwunewH2/(2*pi)); colorbar; title('freq map, Hz');
 i=sqrt(-1);
midte=floor(NTEs/2)+1;
figure;
deltate=(TEs(2)-TEs(1))*.001;
for te=1:NTEs,
    te1=te-midte %for five TEs
 %    imageTE(:,:,te)=imageTE(:,:,te).*exp(-i*(te1*dwu));
  imageTEnoB0(:,:,te)=imageTE(:,:,te).*exp(-i*(te1*deltate*dwunewH2));
  %imagesc(real(exp(-i*(te1*deltate*dwunewH2)))); pause(1);
  %imageTEnoB0(:,:,te)=imageTE(:,:,te);
  signal(te)=sum(sum(imageTEnoB0(:,:,te).*mask)); 
end

signal=signal/sum(sum(mask));
angleu=unwrap(angle(signal));
figure;
plot(angle(signal)*360/(2*pi));hold;

plot(angleu*360/(2*pi));
figure;
   for te=1:NTEs-1,
   freqim(:,:,te)= angle(imageTEnoB0(:,:,te)./imageTEnoB0(:,:,te+1))/(2*pi*.001*(TEs(2)-TEs(3)));
   subplot(2,2,te);hold on; imagesc(freqim(:,:,te));
   
   end
   avefreqmap=mean(freqim,3);
   figure;
   imagesc(avefreqmap);
   freqis=mean(avefreqmap(find(mask>0)))
 %%

 
 CFmatrix=[130, 390, 480]-(390-168)
%CFmatrix=[-48,178, -184]% works without b0 correction
%CFmatrix=[-268, -8,90]
%CFmatrix=[-39,120, 200]%
%CFmatrix=[ -30,188 288];
%CFmatrix=[ -24-260, -24,90-24]; %water is 37
%CFmatrix=[ 37-100-260, 37-100,37]; %water is 37

%
%0left water 186 -45
%water. g;icpse. ;actate/--lactae closer to glucose than water is to glu 
%left -184 mid 178 righ=-48
%with b0mapping left -215 mid -144 and -47

%new b0map -225 -187 -51;

 i=sqrt(-1);
 for ss=1:3,

CF1=CFmatrix(ss);

  
for pp=1:NTEs, %get the ssfp signals

%wei=wei*exp(-i*(phasematrixx(pp)));
wei=exp(i*2*pi*(TEs(pp)-TEs(midte))*.001*CF1); % account for receiver phase. 

weights(pp,ss)=wei;

end
 end
 
 winv = (pinv(weights));


%load ssfpimages57; (real data!) 
%load ssfpimagesjune757.mat 


  clear result; clear water;clear glucose;clear lactate;
    [Ny,Nx,dum]=size(imageTEnoB0(:,:,1));
for xx=1:Nx,
    for yy=1:Ny,
       
       signalin= squeeze(imageTEnoB0(round(xx),round(yy),:));
         result =conj(mtimes(winv, signalin)); % trying to invert the matrix...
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
figure; subplot(1,3,1); imagesc(water);title(sprintf('%s%d','water cf=',CFmatrix(3)));axis equal;axis off;axis tight; subplot(1,3,2); axis off;
imagesc(lactate); axis equal;axis tight; title('lactate');axis off;subplot(1,3,3);imagesc(glucose);axis equal;axis tight;title('glucose');axis off;

pause(2);% testing
   
 outParams.species(1).amps=water;
 outParams.species(2).amps=glucose;
  outParams.species(3).amps=lactate;
  cd(pathTestDir)
  name=sprintf('%s%d','outparams2',series);
  
save(name, 'outParams');
%%
midte=floor(NTEs/2)+1;
if (0)
figure;
 imagenow=squeeze(imageTE(:,:,1));
 imagesc(abs(imagenow));
 mask=roipoly();
 mask=double(mask);
else 
    mask=ones(Nxx,Nxx);
end
NTEu=NTEs; %number of TEs to use.

TEsu=TEs(1:NTEu);

load('C:\Users\Dana Peters\Documents\\papersandCode\Matlab\fwtoolbox_v1_code\mycrazydata.mat')%load data
data=mycrazydata;
%15/6.5
%99793782
data.TE=[];
data.TE=(TEsu-TEsu(midte))*.001
data.images=[];
for te=1:NTEu,
data.images(:,:,1,1,te)=squeeze(imageTE(:,:,te).*mask);
end
yy=data.images;

data.images=single(yy);
figure;
imagesc(abs(data.images(:,:,1,1,1)));
data.FieldStrength=2.3439;
data.FieldStrength=2.333
% or rawObj1.Method.PVM_FrqWork(1)/42.576; 
%2.34;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(pathTestDir);
mydataname=sprintf('%s%d%s','mydata_',series,'.mat');
save(mydataname, 'data');
path(path,'E:\papersandCode\Matlab\fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang');

ppmoff=(4.8-1.3)/2 +1.3;

clear algoParams;
use3=1;
if (0)
outParams=testHierarchicalIDEAL;
else
    
algoParams.species(1).name = 'water';
algoParams.species(1).frequency =4.8-ppmoff;
algoParams.species(1).relAmps = 1;
algoParams.species(2).name = 'glu';
algoParams.species(2).frequency = 3.8-ppmoff;
algoParams.species(2).relAmps = 1;
if use3==1
algoParams.species(3).name = 'lactate';
algoParams.species(3).relAmps = 1;
algoParams.species(3).frequency= 1.3-ppmoff;
end
algoParams.AssumeSinglePeakAsWater=0;%turn on when needed..
algoParams

 [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);
 if algoParams.AssumeSinglePeakAsWater==1
     outParams.species(2).amps=0*outParams.species(2).amps;
     if use3==1
         outParams.species(3).amps=0*outParams.species(3).amps;
     end
     magimage=0*outParams.species(3).amps;
     for te=1:NTEs,
         magimage=magimage+abs(imageTE(:,:,te));
         end
     outParams.species(1).amps=magimage;

 end
end
figure;
nspecies=2;
if use3==1
    nspecies=3;
end
for i=1: nspecies,
    %flipping to get into correct orientation!~!
    outParams.species(i).amps=fliplr(outParams.species(i).amps);
  maxo(i)=max(max( abs(outParams.species(i).amps)));
end
maxi=max(maxo);
subplot(1,3,1); imagesc(abs(outParams.species(1).amps));axis equal; axis off;caxis([0,.7*maxi]); title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); subplot(1,3,2);imagesc(abs(outParams.species(2).amps));
axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,.7*maxi]);subplot(1,3,3);imagesc(abs(outParams.species(3).amps));axis equal; axis off;caxis([0,.7*maxi]);title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
% outParams.species
% figure;

name=sprintf('%s%d','outparams',series);
save(name, 'outParams');
% %call toolbox 
%%

freqmap=(angle(outParams.phasemap))/(2*pi*.001*(TEs(2)-TEs(1)));
imagesc(freqmap)

idealoutname=sprintf('%s%d','shiftimages_',series);
save(idealout, 'outParams');

%%
no_masks=0
if no_masks==1
peakAreax=abs(squeeze(outParams.species(1).amps)); 
figure;imagesc(peakAreax); axis off; axis equal; 

title('choose noise');  maskn=roipoly();
maskmet=zeros(3, Nxx, Nxx);
for i=1:3,
    
peakAreax=abs(squeeze(outParams.species(i).amps)); 
figure;imagesc(peakAreax);title('choose signal'); axis off; axis equal; masks=roipoly();
maskmet(i,:,:)=masks;
end
else
    load snrmasks;
end
for i=1:3,
    masks=squeeze(maskmet(i,:,:));
    peakAreax=abs(squeeze(outParams.species(i).amps)); 
Sig=sum(sum(peakAreax(find(masks>0))))/sum(sum(masks));
sigmax=max(max(peakAreax(find(masks>0))));
noise=std(peakAreax(find(maskn>0)));
SNR=Sig/noise
SNRmax=sigmax/noise

end
save snrmasks maskmet maskn;

%%



anatomyScanFolder='E:\papersandCode\PhantomStudies_data\KPC2H\KPC2H\';
anatomyScanIndex=4;
anatomySliceIndex=1;
%july 23 path
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana200723\dana200723\';
anatomyScanIndex=1;
anatomySliceIndex=12;



anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200806_142803_sm200805_1_1\';
anatomyScanIndex=3;
anatomySliceIndex=11;


anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_090538_sm200824_1_1\';
anatomyScanIndex=9;
anatomySliceIndex=11;%august 24 set2

%%
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_090538_sm200824_1_1\';
anatomyScanIndex=3;
anatomySliceIndex=12;%august 24 set1

%%
anatomyScanIndex=2;
anatomySliceIndex=14;
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_084022_sm200813_1_1\';
%%
%august 20 set 1
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_081352_sm200820_1_1\';
anatomyScanIndex=14;
anatomySliceIndex=12;
%%
%august 20 set 3
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_081352_sm200820_1_1\';
anatomyScanIndex=31;
anatomySliceIndex=12;
%%



% %may 27 phantoms
% anatomyScanFolder='E:\papersandCode\PhantomStudies_data\May272020\2H_May27scans\20200527_165208_dp200527_1_1\'
% anatomyScanIndex=6;
% anatomySliceIndex=12;
% %may 6phantoms
% anatomyScanFolder='E:\papersandCode\PhantomStudies_data\May62020\1H(1)\'
% anatomyScanIndex=2;
% anatomySliceIndex=12;


%%%anatomy scan
dataFullPath='';
anatomyFidFullPath=[dataFullPath,anatomyScanFolder,num2str(anatomyScanIndex),'/fid'];
anatomy2dSeqFullPath=[dataFullPath,anatomyScanFolder,num2str(anatomyScanIndex),'/pdata/1/2dseq'];
read_param_bruker();
PVM_SPackArrSliceOrient_anat=read_param_bruker('PVM_SPackArrSliceOrient',anatomyFidFullPath);
PVM_SPackArrReadOrient_anat=read_param_bruker('PVM_SPackArrReadOrient',anatomyFidFullPath);
disp('-Anatomy data-----------------------------------------------------------------');
disp(['Scan path=',anatomy2dSeqFullPath]);
disp(['PVM_SPackArrSliceOrient=',PVM_SPackArrSliceOrient_anat]);
disp(['PVM_SPackArrReadOrient=',PVM_SPackArrReadOrient_anat]);
img_anat=read_2dseq_bruker([dataFullPath,anatomyScanFolder],anatomyScanIndex,1,0,0,0);
%select slice of interest
img_anat_slice=img_anat(:,:,anatomySliceIndex);
figure; for i=8:18, imagesc(rot90(squeeze(img_anat(:,:,i)),1));title(sprintf('ind %d',i));pause(1); zoom(2); end
 
%mip
[Nx,Ny,dum]=size(img_anat);
for kk=1:Nx,
    for jj=1:Ny
        mip(kk,jj)=mean(img_anat(kk,jj,[5:10,17:18]));
    end
end
%imagesc(mip);
%check for orientation problem (not all cases listed!)
if(~strcmp(PVM_SPackArrSliceOrient,PVM_SPackArrSliceOrient_anat) || ~strcmp(PVM_SPackArrReadOrient,PVM_SPackArrReadOrient_anat))
    warning('* Anatomy and CSI images were not acquired with the same orientation! See PVM_SPackArrSliceOrient and PVM_SPackArrReadOrient parameters! Checking if we can fix this...')
    if(      strcmp(PVM_SPackArrSliceOrient_anat,'coronal') && ...
            strcmp(PVM_SPackArrSliceOrient,'coronal') && ...
            strcmp(PVM_SPackArrReadOrient_anat,'h_f') && ...
            strcmp(PVM_SPackArrReadOrient,'l_r'))
        %rotate anatomy
        img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')
    else
        error('* Anatomy and CSI images were not acquired with the same orientation! See PVM_SPackArrSliceOrient and PVM_SPackArrReadOrient parameters! Checking if we can fix this...')
    end
end
%%
normalizeQuantificationMaps=1;% peak signal for each metabolite normalized to 1, 
%2 peak for all frames/metabolites normalized to 1



clear peakArea2;

outlist=[7,21,37];%july 23
outlist=[8 12 18 23]; %august 6 me fisp
outlist=[9 13 19 24]; %august 6 ggre fisp
outlist=[36,45,49] %august 23 set 2 me fisp
outlist=[37 46]%august 24 set2 me gre
outlist=[4, 7 ,15 22];%aug 24 set 1
outlist=[4, 7 ,15 22];%aug 24 set 1
outlist=[13,16]; %august24 me gre set1
%outlist=[6 10 15] %aug 13 set 1

%outlist=[7 11 16 22] %aug 13 set 1 gre
%outlist=[6,8,17,26]; % august 20 set 1 me fisp
%outlist=[9,18,27]; % august 20 set 1 me gre
outlist=[58,67]%  68 is mge,  cant get 73 (me fisp)-- august 20 set 3
outlist=[66]; %late aug set 3
nTimes=length(outlist);
% for tt=1:nTimes,
%     load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
 load(sprintf('%s%d%s','outparams',outlist(1),'.mat'));
 waterpeakbaseline=1; %glucose, its swapped
 clear peakAreaHD0
 
peakAreaHD0(:,:)=abs(squeeze( outParams.species(waterpeakbaseline).amps)); %water


[Nxx,Nyy,dum]=size(peakAreaHD0);
nVoxels2=Nxx;

if normalizeQuantificationMaps==4
        C10=max(peakAreaHD0(:)); %max for current water...
        
        calibrationfactor=(10/C10)*[1,1/(2*5.7),1/(2*2.8)]; %mmol%
             % water glucose lactate for ssfp
       else 
           calibrationfactor=[1,1,1];
       end
%max for this dataset (normalization)

if (normalizeQuantificationMaps==2 || normalizeQuantificationMaps==1)
  for tt=1:nTimes
        for ii=1:3,
        clear outParams;
        load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
        imagexx=outParams.species(ii).amps;
maxoo(tt,ii)=max(max(abs(imagexx)));
        end
  end
end
if (normalizeQuantificationMaps==2)
  maxforalltime=max(maxoo(:));
  calibrationfactor=(1/maxforalltime)*[1 1 1];
end
  if (normalizeQuantificationMaps==1)
  maxforalltime=max(maxoo(:));
  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);

 img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')

        
        
         
       

       
       

    

% for tt=1:nTimes,
%     load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
        
   %  Needs to be refined.  in terms of shifts for both 
   %  anatomy and 
   nSlices=1;
NR=nTimes;

nVoxelsQuantificationMaps=Nxx;
label={'water', 'glucose', 'lactate'};
 
 maxForAll=1;
 
 for ii=1:3,

for s=1:nSlices
    %read anatomic image
    protonImg=img_anat_slice;
    %making it really square
    nVoxelsProtonImg=size(protonImg,1);
    %protonImg=imresize(protonImg,[nVoxelsProtonImg nVoxelsProtonImg]);
    protonImg=imresize_notoolbox(protonImg,nVoxelsProtonImg/nVoxelsProtonImg(1),'cubic');
    %normalize it and convert it to a full rgb vector
    protonImg=protonImg-min(protonImg(:));
    protonImg=protonImg./max(protonImg(:));
    protonImg=repmat(protonImg,[1,1,3]);
    %max for this slice (normalization)
    maxForThisSlice=1;%max(squeeze(peakArea2(s,:)));
 clear carbonImgs
    for r=1:nTimes
        %normalize the carbon image
        %0=do nothing
        %1=normalize - repetitions (at least one red voxel on each repetitions)
        %2=normalize - slices (at least one red voxel for each slice)
        %3=normalize - all the data (at least one red voxel)
        clear outParams;
        load(sprintf('%s%d%s','outparams',outlist(r),'.mat'));
        kii=ii; %deal with swaps!!
%         if ii==1 %me fisp terrible swaps.
%             kii=3;
%         elseif ii==2;
%             kii=1;
%         elseif ii==3
%             kii=2;
%         end
%         if r==1 &&ii==1
%             kii=2;
%         end
%           if r==1 &&ii==2
%         kii=1;
%           end
        peakArea2(:,:)=abs(squeeze( outParams.species(kii).amps))*calibrationfactor(ii); %water
   


        switch(normalizeQuantificationMaps)
            case 0
                carbonImg=squeeze(peakArea2);
                   case 1
                carbonImg=squeeze(peakArea2);
               
               
            case 2
                carbonImg=squeeze(peakArea2)/maxForAll;
                
              case 4
                carbonImg=squeeze(peakArea2)/maxForAll;
        end
        
        %no negative value (!)
        carbonImg(carbonImg<0)=0;
        %resize to proton image size without smoothing effect
        %carbonImg=imresize(carbonImg,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');
        %carbonImgRaw=imresize(carbonImgRaw,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');
        carbonImg=imresize_notoolbox(carbonImg,nVoxelsProtonImg/nVoxelsQuantificationMaps,'nearest');
       %store
      
        protonImgs(s,:,:,r,:)=protonImg;
        carbonImgs(s,:,:,r)=carbonImg;
        


end
end
    %spatial shift calculation for 13C/1H overlaying
shiftXY=-0.5*nVoxelsProtonImg/Nxx;
%shiftXY=0; %WARNING SET THIS TO 0!!! DANA!!!

fp=figure;
imagesc(reshape(permute(protonImgs,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR,3]));
hold on;
h=imagesc((1:(nVoxelsProtonImg*NR))+shiftXY,(1:(nSlices*nVoxelsProtonImg))+shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));
hold off
adata=reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]);
set(h,'AlphaData',adata);
axis equal;axis tight;
axis off; colormap jet; 
colorbar;
title(sprintf('%s%s%s%d%s%d','Anatomic overlay for',label{ii},'scale (mMol)=',maxForAll, 'time', nTimes));
Npp=nVoxelsProtonImg;
end
% 
% switch(ii)
%     case 1
% allwater(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
% 
%     case 2
% allglucose(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
%  case 3 
% 
%  alllactate(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
% end
%  


%%
figure;imagesc(abs(squeeze(imageTE(:,:,1))))
mask=roipoly();

B0map=zeros(Nxx,Nxx);
for ii=1:Nxx,
    for jj=1:Nxx,
        if (mask(ii,jj)==1)
       ydata=squeeze(imageTE(ii,jj,:))';
       ydata=ydata;
       xdata=TEs*.001;
       xdata=xdata;
      [ a , newsig ] =vaTEB0( ydata,xdata)
      B0map(ii,jj)=a(1);
        end
    end
end
figure; imagesc(B0map);

%%

for i=1:3,
    
peakAreax=abs(outParams.species(i).amps); %peakArea2)
figure;imagesc(peakAreax);title('choose signal'); axis off; axis equal; masks=roipoly();

title('choose noise');  maskn=roipoly();

Sig=sum(sum(peakAreax(find(masks>0))))/sum(sum(masks));
noise=std(peakAreax(find(maskn>0)));
SNR=Sig/noise


end
%%



figure;imagesc(angle(imageTE(:,:,1))); title('roi 1');
mask1=roipoly();
imagesc(angle(imageTE(:,:,1))); title('roi 2');
mask2=roipoly();

imagesc(angle(imageTE(:,:,1))); title('roi 3');
mask3=roipoly();

midte=floor(NTEs/2)+1;
fp33=figure;
for i=1: NTEs,
    imagenow=squeeze(imageTE(:,:,i));%-squeeze(imageTE(:,:,midte));
    
  phase1(i)= mean(angle(squeeze(imagenow(find(mask1>0)))));
  phase2(i)= mean(angle(squeeze(imagenow(find(mask2>0)))));
  phase3(i)= mean(angle(squeeze(imagenow(find(mask3>0)))));
  figure(fp33);hold on;subplot(3,2,i); imagesc(squeeze(angle(imagenow)));title(sprintf('%s%f','TE ',TEs(i)));

end
  figure;
  

  subplot(1,3,1);plot(TEs,phase1,'b*');
     subplot(1,3,2);plot(TEs,phase2,'b*');
      subplot(1,3,3); plot(TEs,phase3,'b*');


phasediff1=phase1;
phasediff2=phase2;
phasediff3=phase3;
%%

freq1=(phasediff1(2)-phasediff1(1))/(2*pi*0.001*(TEs(2)-TEs(1)));
freq2=(phasediff2(3)-phasediff2(2))/(2*pi*0.001*(TEs(3)-TEs(2)));
freq3=(phasediff3(2)-phasediff3(1))/(2*pi*0.001*(TEs(2)-TEs(1)));
phasetest1=(360*0*TEs*0.001);
phasetest2=360*(4.8-3.9)*98*TEs*0.001;
phasetest3=360*(3.9-2.05)*98*TEs*0.001;
freq1x=4.8*98;
freq2x=3.9*98;
freq3x=127;
offo=(freq1x+freq2x)/2-(freq1x)
%offo=0;

omega1=freq1-freq1x+offo;
omega2=freq2-freq2x+offo;
omega3=freq3-freq3x+offo;

disp(offo)
disp(omega1)
disp(omega2)
disp(omega3)


 
