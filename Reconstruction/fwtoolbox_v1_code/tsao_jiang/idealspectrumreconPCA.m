

addBrukerPaths;

% Determine base directory (location of this script)
baseDir = fileparts(mfilename('fullpath'));

% Specify location of test data (5 slices of a kiwi).
pathTestData = fullfile(baseDir,['TestData', filesep, '2', filesep ,'pdata', filesep, '1']);




%% ==== Importing rawData =================================================
%pathTestData='G:\DMIdata\20200227_162548_dp200227_Dphantomb_1_1\51\'
close all; 
clear all;
%%
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20201125_143534_zDCP_HDF_2hphantom_1_1\'
ssfp=1;
serieslist=77;
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\mice363840\mice36\';
anatomyScanIndex=4;
anatomySliceIndex=6;
%%
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\mice363840\mice36\';
anatomyScanIndex=4;
anatomySliceIndex=6;
% Elton's data set.
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\mice363840\mice36\'

ssfp=1;
serieslist=[11,14,16,18,20];

%% when animal died 
% august 20 set 2

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_094833_sm200820b_1_1\';
ssfp=1;
serieslist=[40];
%serieslist=17;
%serieslist=26;
% serieslist=9;
% ssfp=0;
%august 20 set 1

anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_081352_sm200820_1_1\';
anatomyScanIndex=19;
anatomySliceIndex=12;

%%
%%Feb 2021 phantom data
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana210201phantomsSpectralTandT1\dana210201';
anatomyScanIndex=3;
anatomySliceIndex=12;

ssfp=1;
serieslist=[16] %19 = 60 deg flip
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana210201phantomsSpectralTandT1\dana210201\'
%%
serieslist=21; %phantom may27  
ssfp=1;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\May272020\2H_May27scans\20200527_170302_dp200527b_1_1\' 
%pathTestData='E:\papersandCode\dana\2H_May27scans\20200527_170302_dp200527b_1_1\19\pdata\1\dicom\MRIm1.dcm'  %54
%pathTestData='E:\papersandCode\2H\54\pdata\1\dicom\MRIm1.dcm'  %54
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana200723\dana200723\';
anatomyScanIndex=1;
anatomySliceIndex=12;

%%
clear all;
close all;

serieslist=15; %phantom june 15, 15 is me ssfp 13 is csi ---25 is mge (diff fov) 26 is another ssfp with diff carrier
ssfp=1;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\june15\13\' 

anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana200723\dana200723\';
anatomyScanIndex=1;
anatomySliceIndex=12;

%%
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\June72020\1\'
serieslist=5;
ssfp=1;
%%
pathTestDir='E:\papersandCode\PhantomStudies_data\KPC2H\KPC2H\'
series=12;
ssfp=1;


%%
close all;
clear all;
pathTestDir='C:\Users\Dana Peters\Documents\\papersandCode\PhantomStudies_data\dana200723\dana200723\'
serieslist=[7,21,37];
%serieslist=37;
ssfp=1;
%serieslist=8;
%serieslist=[8,22,38];

%serieslist=[37];
%july 23 path
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\dana200723\dana200723\';
anatomyScanIndex=1;
anatomySliceIndex=12;

%%
%august 6

clear all;
close all;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200806_151543_sm200805b_1_1\'
serieslist=[8 12 18 23];
ssfp=0;
%8 12 18 23;
% series=24;
% ssfp=0
serieslist=9;

%serieslist=23;
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200806_142803_sm200805_1_1\';
anatomyScanIndex=3;
anatomySliceIndex=11;


%9 13 19 24 ME GRE

%%
%august 24 set 2
close all;
clear all;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_095234_sm200824b_1_1\'
series=16;
ssfp=1;

%37 46 gre me set 2
serieslist=[36 45 49];% me fisp set2
% serieslist=45;
% serieslist=37;
% ssfp=0;
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_090538_sm200824_1_1\';
anatomyScanIndex=9;
anatomySliceIndex=11;%august 24 set2

%%
close all;
clear all;
%august 24  set 1
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_095234_sm200824b_1_1\'
%series=16;
ssfp=1;
serieslist=[4 7 15 22]; %set1

% ssfp=0
% serieslist=13;

anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200824_090538_sm200824_1_1\';
anatomyScanIndex=3;
anatomySliceIndex=12;%august 24 set1
%4 7 15 22 me fisp set 1
%13 16 mgre set 1

%% aug 13 set 2
close all;
clear all;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_101915_sm200813b_1_1\';
ssfp=1;
serieslist=[27  29, 34, 42]
%serieslist=42;=
%serieslist=[31 39];%gre
%serieslist=31;
%ssfp=0;
anatomyScanIndex=9;
anatomySliceIndex=10;% changed from 9?
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_084022_sm200813_1_1\';
%%
%csiFidScanIndex=[6 10 15]% me fisp set 1
%csiFidScanIndex=[7 11 16 22]% me gre set 1
%%

%% aug 13 set1
clear all;
clear all;

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_101915_sm200813b_1_1\';
ssfp=0;
serieslist=[6 10 15];
serieslist=7;
%serieslist=[7 11 16 22]% me gre set 1
%serieslist=15;
anatomyScanIndex=2;
% ssfp=0;
% serieslist=11;
anatomySliceIndex=14; %set1
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200813_084022_sm200813_1_1\';
%csiFidScanIndex=[6 10 15]% me fisp set 1
%csiFidScanIndex=[7 11 16 22]% me gre set 1
%%
%august20 set 1
clear all;
clear all;

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_094833_sm200820b_1_1\';
ssfp=1;
serieslist=[6, 8 17 26];
%serieslist=17;
%serieslist=26;
% serieslist=9;
% ssfp=0;
%august 20 set 1
serieslist=6
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_081352_sm200820_1_1\';
anatomyScanIndex=14;
anatomySliceIndex=12;

%csiFidScanIndex=[6 8 17 26]% me fisp set 1  6 pre injection
%csiFidScanIndex=[9 18 27]% me gre set 1
%% aug 20 set 3
close all;
clear all;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_094833_sm200820b_1_1\';
ssfp=1;
serieslist=[58 67]%
%serieslist=[58 67 ]% set73 doesnt open, missing ]% me fisp set 3 all post injection
%csiFidScanIndex=[68]% me gre set 3

%august 20 set 3
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\DanaAug20\20200820_081352_sm200820_1_1\';
anatomyScanIndex=31;
anatomySliceIndex=12;

%% late august set 1
% 1H 
% 8 anatomy SL 14
% 11 B0 (only as 3d)
% 
% 2 things bad in this dataset: 
% CSI's have different slice thickness
% ME FISP has wrong offset
clear all;
ssfp=1;

serieslist=[7,9,20];%me fisp   19-21 ME FISP varying FA, last me fisp is 2 hours later dropping it.
%serieslist=[10,17, 27];% megre 27-28 varying TR?
%late august set 2
%serieslist=20;
% serieslist=10;
% ssfp=0;
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\2H\'
%csiFidScanIndex=[6,18]%8x 8 no pre
%csiFidScanIndex=[15]%32x 8 no pre
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\anatomy\';
anatomyScanIndex=8;
anatomySliceIndex=14;% supposed to be 9, but 12 might be better?



%%
clear all

%late august set 2
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\2H\'

anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\anatomy\';
anatomyScanIndex=15;
anatomySliceIndex=9;%this supposd to be but i think 12 might be better?
anatomySliceIndex=12;
serieslist=[47, 51]%me ssfp
%serieslist=47;
ssfp=1;

% serieslist=[45,46,56,57]; %me gre
%serieslist=45;
 %ssfp=0;
% 

%%
%%
close all; 
clear all;
%late august set 3
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\2H\'
csiFidScanIndex=[63,76]%8x 8 no pre
%csiFidScanIndex=[77]%32x 8 no pre
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\2HspetlateAug20\anatomy\';
anatomyScanIndex=20
anatomySliceIndex=9;
serieslist=[64 66 75 85]% me fisp  all 80deg flips
%serieslist=75;
ssfp=1;
%serieslist=[73 74 75]% me fisp varying fa 60, 40, 90
%ssfp=0;
%serieslist=[67,68, 83, 84]% two pairs of me gre varying TR?flip? 67=30/30 68=95/90. ditto other pair
% serieslist=68;
% ssfp=0;
%% very late sept 7 set 1
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\'
ssfp=1;
serieslist=[97,106];
%csiFidScanIndex=[77]%32x 8 no pre
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\';
anatomyScanIndex=8
anatomySliceIndex=13;
%%
clear all
% very late sept 7 set 2
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\'
ssfp=1;
serieslist=[123 125 133 141];
%me gre are 126-127 135-136, 
%csiFidScanIndex=[119, 134];
%csiFidScanIndex=[77]%32x 8 no pre
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\';
anatomyScanIndex=13
anatomySliceIndex=12;

% cancer mouse (the tumors are too large by now, so please
% when plotting these data indicate)
% 13 anatomy SL 12
% 16 B0
% 
% 118 1D
% 119 CSI 8
% 123 ME FISP
% INJECTION
% 124 1D
% 125 ME FISP
% 126 127 MGE
% 128-131 lcFISP
% 132 CSI 32
% 133 ME FISP
% 134 CSI 8
% 135 136 MGE
% 137-140 lcFISP
% 141 ME FISP
% 142 143 MGE
% 144 1D
%% PHANTOMS
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20200907_142716_sm200907b_1_1\'
ssfp=1;
serieslist=[42 43 44 45 46 47 48 49 50]
% phantom 3 tubes
serieslist=[61 62 63 64 65 66]
serieslist=40;
serieslist=67;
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
%% kpc2h
%
close all
clear all

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\KPC2H\KPC2H\'
ssfp=1;
serieslist=[12]
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\KPC2H\KPC2H\';
anatomyScanIndex=4;
anatomySliceIndex=15;

% serieslist =13;
% ssfp=0;
%%
close all
clear all

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\EltonsKPCdatatimesseries\20210909_101308_elton_batch7_mouse4_2021_09_09_elton_batch7_1_1(1)\20210909_101308_elton_batch7_mouse4_2021_09_09_elton_batch7_1_1\'
ssfp=1;
serieslist=[8 10 12 14 16 18 20 22 24 26 28 30 32 34 36 38 40 42 44 46 48 50 52 54]
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\EltonsKPCdatatimesseries\20210909_101308_elton_batch7_mouse4_2021_09_09_elton_batch7_1_1(1)\20210909_101308_elton_batch7_mouse4_2021_09_09_elton_batch7_1_1\';
anatomyScanIndex=5;
anatomySliceIndex=7;
%%

%% Eltons data set mouse 3.looked great. 
%
close all
clear all

pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\EltonsKPCdatatimesseries\20210908_095059_elton_batch7_mouse3\'
ssfp=1;
serieslist=[8 11 13 15 17 19 21 23 25 27 29 31 33 35 37 39 41 43 45 47 49 51 53 55 57 59]
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\EltonsKPCdatatimesseries\20210908_095059_elton_batch7_mouse3\';
anatomyScanIndex=5;
anatomySliceIndex=7;
%serieslist=10;
% serieslist =13;
% ssfp=0;
%%



use3=1; %change to zero to just study water/glu
downsample=0; %change to 1 to reduce resolution by 2.
zerofill=1;


for tt=1:length(serieslist)
    
    if tt<4
        use3=0;%no lactate in 1st glucose frame. 
    else use3=1;
    end
    
    series=serieslist(tt);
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
Timestamp{tt}=rawObj1.Acqp.ACQ_time;

TRvals(tt)=rawObj1.Method.PVM_RepetitionTime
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
fp3=figure;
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
     data=squeeze(rawObj1.data{1}(1,:,te:NTEs:32*NTEs));
   % data=squeeze(rawObj1.data{1}(1,:,te:NTEs:64*NTEs));

    if fermifilter==1
        data=data.*wll;
    end
    if downsample==1
       data(1:10,:)=0;
        data(27:32,:)=0;
          data(:,1:Nxxb/4)=0;
        data(:,3*Nxxb/4+1:Nxxb)=0;
    end
      if downsample==3
       data(1:8,:)=0;
        data(29:32,:)=0;
          data(:,1:Nxxb/4-2)=0;
        data(:,3*Nxxb/4+1+2:Nxxb)=0;
    end
    if downsample==2
      
          data(:,1:Nxxb/8)=0;
        data(:,7*Nxxb/8+1:Nxxb)=0;
    end
    
    
    
    if (1)%(Ny<Nxx) %zerofile
         datnew=zeros(Nxx,Nxx);
            datnew1=zeros(Nxx,Nxx);
         datnew1(padx+1:Nxx-2-padx,pady+1:Nxx-pady)=data(2:Nxxb-1,:);
         size(datnew1)
         datnew=wshift('2d',datnew1,[2,1]);% did this to center the spectrum.
%         datnew(17,:)=0;%just to remove a line in augu 13 set 1
%         datnew(16,:)=0;
       %imagesc(real(squeeze(datnew)));pause(0.5);
    end
      if downsample==4 %after zerofilling go to 8x8
       datnew(1:Nxx/2-4,:)=0;
        datnew(Nxx/2+4:Nxx,:)=0;
          datnew(:,1:Nxx/2-4)=0;
        datnew(:,Nxx/2+4:Nxx)=0;
    end
    te
   % timedata(tt,:,:,te)=datnew; %store data in time.
   
   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
    timedata(tt,:,:,te)=imageTE(:,:,te);
   if te<7
      % figure(fp3);subplot(3,2,te); imagesc(squeeze(log(abs(datnew))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
%figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
%figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));

   end
end

figure;

end  % end time loop!!
%kt specturm
ktdata=fftshift(fft(fftshift(timedata(:,:,:,:),1),[],1),1);
 imagesc(log(abs(squeeze(ktdata(:,32,:,1)))));colormap gray;
 
%%
tricksmode=0;% 2 is tricks, 1 is slowmode... 0 is normal
mask32=ones(32,32); %32x32
maska= ones(18,18); %18x18
maskbb=ones(26,26);
mask64=ones(64,64);
maska64 = padarray(maska,[(64-18)/2,(64-18)/2],0,'both');
maskbb64=padarray(maskbb,[(64-26)/2,(64-26)/2],0,'both');
maskb64=maskbb64-maska64;
maskc64 =mask64-maskbb64;
imagesc(maska64+2*maskb64+3*maskc64)
%8 with no tricks 12 with tricks. 26 normal.
frames=13; %length(serieslist)
for tt=1:frames,
     if tt<3
        use3=0;%no lactate in 1st glucose frame. 
    else use3=1;
    end
    
      if tricksmode==0
        ta=tt;
        tb=tt;
        tc=tt;
        deltaT=1;
      end
      if tricksmode==1 %view sharing.... ABCABCABC
          t0=3*(tt-1)+1;
        ta=t0;
        tb=t0+1;
        tc=t0+2;
        deltaT=3;
      end
         if tricksmode==2 %tricks.
          %[ABACABAC
          avals=[1 3 5 7 9 11 13 15 17 19 21 23 25]
          bvals=[2 2 6 6 10 10 14 14 18 18 22 22 26 26]
              cvals=[ 4 4 8 8 12 12 16 16 20 20 24 24];
        ta=avals(tt);
        tb=bvals(tt);
        tc=cvals(tt);
          deltaT=2;
      end
    
      for te=1:NTEs, 
    kspaTE=  squeeze(timedata(tt,:,:,te));
  
      ak= maska64.*squeeze(timedata(ta,:,:,te)) 
         bk= maskb64.*squeeze(timedata(tb,:,:,te)) 
          ck= maskc64.*squeeze(timedata(tc,:,:,te)) 
      kspaTE=ak+bk+ck;
    
    
 
     imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(kspaTE))))/1000; 
      end
      
midte=floor(NTEs/2)+1;
if (0)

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
if ssfp==1
data.TE=(TEsu-TEsu(midte))*.001
else
    data.TE=(TEsu)*.001
end
    
data.images=[];
figure;
for te=1:NTEu,
data.images(:,:,1,1,te)=squeeze(imageTE(:,:,te).*mask);
subplot(1,5,te); imagesc(abs(data.images(:,:,1,1,te)));axis equal;axis off;
end


if (0)
load dwunewset3lateaug.mat
% yeilds dwunew % in hz Rad
data.TE

for te=1:NTEu,
data.images(:,:,1,1,te)=squeeze(imageTE(:,:,te)).*exp(-sqrt(-1)*data.TE(te).*dwunew);



end
end


yy=data.images;

data.images=single(yy);
figure;
%imagesc(abs(data.images(:,:,1,1,1)));
%data.FieldStrength=2.3439;
data.FieldStrength=2.333
% or rawObj1.Method.PVM_FrqWork(1)/42.576; 
%2.34;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(pathTestDir);
mydataname=sprintf('%s%d%s','mydata_',series,'.mat');
save(mydataname, 'data');
path(path,'E:\papersandCode\Matlab\fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang');

lac=1.3
wa=4.8
gluc=3.7;
%eltons values
lac=1.2
wa=4.7
gluc=3.6;
poop=0;% for the poop loop
%for poop=-.3:.05:.3,%:0.1:0.5,
ppmoff= 2;%eltons value 
%ppmoff=(gluc-lac)/2+lac;%old value




clear algoParams;

if (0)
outParams=testHierarchicalIDEAL;
else
    
    
algoParams.species(1).name = 'water';
algoParams.species(1).frequency =wa-ppmoff;
algoParams.species(1).relAmps = 1;
algoParams.species(2).name = 'glu';
algoParams.species(2).frequency =gluc-ppmoff;
algoParams.species(2).relAmps = 1;
if use3==1
algoParams.species(3).name = 'lactate';
algoParams.species(3).relAmps = 1;
algoParams.species(3).frequency= lac-ppmoff+poop;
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
for i=1: nspecies,
    %flipping to get into correct orientation!~!
    %%FLIPLR...
    outParams.species(i).amps=fliplr(outParams.species(i).amps);
  maxo(i)=max(max( abs(outParams.species(i).amps)));
end
if use3==0 % a placeholder. 
    outParams.species(3).amps=0*outParams.species(2).amps; 
end
subplot(1,4,1); imagesc(abs(outParams.species(1).amps));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency));% caxis([0,.7*maxi]);
subplot(1,4,2);imagesc(abs(outParams.species(2).amps));
axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));%caxis([0,.7*maxi]);
subplot(1,4,3);
if use3==1 imagesc(abs(outParams.species(3).amps));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency)); end;
axis equal; axis off;%caxis([0,.7*maxi]);
subplot(1,4,4);imagesc(abs(outParams.fiterror));axis equal; axis off;title('fit error');
% outParams.species
% figure;
% if tt==2  outParams.species(2)=outParams.species(1); %swap
%  end
glusig1t(tt)=sum(sum(abs(outParams.species(2).amps(find(maskg>0)))))/sum(sum(maskg))
glusig2t(tt)=sum(sum(abs(outParams.species(2).amps(find(maskl>0)))))/sum(sum(maskl))

lacsigt(tt)=sum(sum(abs(outParams.species(3).amps(find(maskl>0)))))/sum(sum(maskl))
magimage=0*outParams.species(1).amps;
     for te=1:NTEs,
         magimage=magimage+abs((imageTE(:,:,te))).*abs((imageTE(:,:,te)));
         end
magimage=sqrt(magimage);
%imagesc(abs(imageTE(:,:,3)));title('te=0 image');
%end %end poop
figure;

name=sprintf('%s%d','outparams',tt);
save(name, 'outParams');
% %call toolbox 

end% tt  timelist
figure;hold on;
plot(1:12,glusig1,'r*-');plot(1:12,glusig2,'ro-');plot(1:12,lacsig,'g*-');legend('kidney','gluc in tumor','lactate');
%%
 %%  START SVD!! NOT USING THIS YET BUT THAT IS THE GOAL!!
 
 [tres,dumx,dumy,dume]=size(timedata);
 figure;
 for i=1:tres,
     imagesc(abs(squeeze(timedata(i,:,:,3))));
     pause(.4);
 end
 %%
 timedata1=squeeze(timedata(:,:,:,3));% 3rd echo only
  timedata2=permute(timedata1,[2,3,1]);
timedata3=reshape(timedata2,[Nxx*Nxx,tres]);
 [U,S,V] = svd(timedata3);
 
 %%
 fp=figure;hold off;
 plot(2:tres,(max(S(:,2:tres))))% the singular values..)
 [indy, indx]=find(S~=0) % along the 1,1, 2,2, 3,3, axis...else all zeros.
%%
figure;subplot(1,2,1);
plot((abs(V(:,1))))
hold on; 
%1st and 2nd 3rd pca
plot((abs(V(:,2))))
plot((abs(V(:,3))))
subplot(1,2,2);
plot((abs(Vl(:,1))))
hold on; 
%1st and 2nd 3rd pca
% plot((abs(Vl(:,2)))) %low eigenvectors
% plot((abs(Vl(:,3))))
%%
Vchop=V;% truncate the PCA terms...
Vchop(:,4:tres)=0;%only 3! keep only the first three eigenvectors.
%% 
%from the SVD recalculate the cine images and show that they are similar to
%original even with only first three eigenvectors.
fp=figure; hold on; set(fp, 'WindowStyle', 'Docked');
figure(fp); hold off;
timedata4=U*S*transpose(Vchop);
%imagesc((abs(xfdata2(:,:,10))));%difference in xfdata with full and truncated pca's


timedata5=reshape(timedata4,[Nxx,Nxx,tres]); %ifft not right need fft?
 figure;
 for i=1:tres,
     imagesc(abs(squeeze(timedata5(:,:,i))));
     pause(.4);
 end
 %%
%%

time3=[0:21:7*21]
time2=[0:14:12*14];
time1=[0: 7:25*7]

figure;hold on;
plot(time3,glusig1,'ro-','LineWidth', 3);plot(time3,glusig2,'ro-','LineStyle','--','LineWidth', 3);plot(time3,lacsig,'ro-','LineStyle',':','LineWidth', 3);legend('kidney','gluc in tumor','lactate');
% figure;hold on;
% plot(time1,glusig1true,'r*-');plot(time1,glusig2true,'ro-');plot(time1,lacsigtrue,'g*-');legend('kidney','gluc in tumor','lactate');
% figure;hold on;
plot(time2,glusig1t,'bo-','LineStyle','-','LineWidth', 3);plot(time2,glusig2t,'bo-','LineStyle','--','LineWidth', 3);plot(time2,lacsigt,'bo','LineStyle',':','LineWidth', 3);legend('Glucose in Kidney','Glucose in tumor','Lactate');
plot(time1,glusig1true,'go-','LineStyle','-','LineWidth', 3);plot(time1,glusig2true,'go-','LineStyle',':');plot(time1,lacsigtrue,'go-','LineStyle',':','LineWidth', 3);legend('Glucose in Kidney','Glucose in tumor','Lactate');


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
figure; for i=anatomySliceIndex-1:anatomySliceIndex+1, imagesc(rot90(squeeze(img_anat(:,:,i)),-1));title(sprintf('ind %d',i));
    img_anat_rot(:,:,i+2-anatomySliceIndex)=fliplr(rot90(squeeze(img_anat(:,:,i)),-1));  pause(1); zoom(2); end
       % Create a new montage containing only the first 9 images.
       measurevolume=0
       
       if (measurevolume)
           Nz=size(img_anat,3);
           masktum=0*img_anat;
           for i=1:Nz, imagesc(rot90(squeeze(img_anat(:,:,i)),-1));title(sprintf('ind %d',i));
           masktum(:,:,i)=roipoly();
           end
        
          tumorvol=sum(sum(sum(masktum)));   
          end 
 maxval=max(max(max(img_anat_rot)));
  montage(img_anat_rot/(0.6*maxval));
  voxel=[0.2 0.2 0.8];
  path(path,'C:\Users\Dana Peters\Documents\papersandCode\Matlab\NIFTI_20110921');
   nii= make_nii(img_anat, voxel);   
   fname=sprintf('%s%d%s','allslices',anatomyScanIndex,'.nii');
  save_nii(nii, fname);
  clear nii
  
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
        %ROT90
        img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')
    else
       warning('* Anatomy and CSI images were not acquired with the same orientation! See PVM_SPackArrSliceOrient and PVM_SPackArrReadOrient parameters! Checking if we can fix this...')
    end
end


normalizeQuantificationMaps=1;% peak signal for each metabolite normalized to 1, 
%2 peak for all frames/metabolites normalized to 1

%nostick, 2 stick, one stick

%%
clear peakArea2;

normalizeQuantificationMaps=1;%
outlist=serieslist;

%frames=length(outlist);
nTimes=frames; %length(outlist);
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
waterlist=ones(30,1);
gluclist=2*ones(30,1);
lactlist=3*ones(30,1);
% waterlist=[1 1 3   1 1]% reararnage in needed...
% gluclist=[2 2 1   2,2]
% lactlist=[3,3,2, 3,3]
% % % % % 
 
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
        load(sprintf('%s%d%s','outparams',tt,'.mat'));
        imagexx=outParams.species(kii).amps;
        if ii==2 &&  tt==4
            if exist('maskglu')==0
            imagesc(abs(imagexx));title('choose gluc');
            maskglu=roipoly();end
            end  
            if ii==3 && tt==8
                     if exist('masklact')==0
            imagesc(abs(imagexx));title('choose lact');
            masklact=roipoly(); end
            end
        
        allspecies(tt,ii,:,:)=imagexx;
   
        maxoo(tt,ii)=max(max(abs(imagexx)));
        end
        
       
  end
  clear lactsigall;
  clear glucsigall;
  
        for tt=1:nTimes, lactsig=sum(sum(masklact.*squeeze(allspecies(tt,3,:,:))))/sum(sum(masklact));
         glucsig=sum(sum(maskglu.*squeeze(allspecies(tt,2,:,:))))/sum(sum(maskglu));
 lactsigall(tt)=abs(lactsig);
 glucsigall(tt)=abs(glucsig);end;
end

figure; hold on;
time=1:deltaT*7:7*(deltaT)*length(glucsigall);
plot(time, lactsigall,'g*-');

 plot(time, glucsigall,'r*-'); legend ('lactate','glucose');

  maxforalltime=max(maxoo(:));
  if maxforalltime==0
      maxforalltime=1;end
if (normalizeQuantificationMaps==2)
  maxforalltime=max(maxoo(:));

  calibrationfactor=(1/maxforalltime)*[1 1 1];
end
  if (normalizeQuantificationMaps==1)

  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);
%rot90
 img_anat_slice=rot90(img_anat_slice,1);
%img_anat_slice=flipud(img_anat_slice);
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
 fp=figure;hold on;
 fp3=figure;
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
    protonImg=protonImg./(0.70*max(protonImg(:)));%can add scale factor here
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
        load(sprintf('%s%d%s','outparams',r,'.mat'));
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
shiftXY=-16;
%shiftXY=-12;%this value perfect for aug 20 set 1 serties 25 the bladder...anatomysliceindex=15
%shiftXY=-0.5*nVoxelsProtonImg/Nxx;%neg without flipud for disaply
%shiftXY=0; %WARNING SET THIS TO 0!!! DANA!!!
%shiftxy was changed below  in SIGN (for x andy) to accomodate for flipud of the images...

if (1)
subplot(3,1,ii);
imagesc(reshape(permute(protonImgs,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR,3]));
hold on;
h=imagesc((1:(nVoxelsProtonImg*NR))-shiftXY,(1:(nSlices*nVoxelsProtonImg))-shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));
hold off
adata=reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]);
set(h,'AlphaData',adata);
axis equal;axis tight;
axis off; colormap jet; 
colorbar;
title(sprintf('%s%s','Anatomic overlay for ',label{ii}),'FontSize',16);
end

if (0) %zoomed views..
    figure(fp);
subplot(3,1,ii);
    protonImgs1=protonImgs(:,25:174,25:174,:,:);
    carbonImgs1=carbonImgs(:,25:174,25:174,:);
nVoxelsProtonImg1=size(carbonImgs1,2)

%fp=figure;
imagesc(reshape(permute(protonImgs1,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1*NR,3]));
hold on;
h=imagesc((1:(nVoxelsProtonImg1*NR))+shiftXY,(1:(nSlices*nVoxelsProtonImg1))-shiftXY,reshape(permute(carbonImgs1,[2,1,3,4]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1*NR]));
hold off
adata=reshape(permute(carbonImgs1,[2,1,3,4]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1*NR]);
set(h,'AlphaData',adata);
axis equal;
axis off;axis tight;
colorbar;
colormap jet;
title(['Anatomical overlays(w/ zf)',label{ii}],'fontSize',16);
%title(['Interpolated maps overlayed on anatomic images ',num2str(nVoxelsProtonImg),'x',num2str(nVoxelsProtonImg),' voxels, ',num2str(nSlices),' slices, ',num2str(NR), ' repetitions']);
end 

if (1)
    
    nVoxelsProtonImg1=size(carbonImgs,2)
% movie
% Prepare the new file.
if ii==1
    vidObj = VideoWriter('peaks1.avi');
end
if ii==2
      vidObj = VideoWriter('peaks2.avi');
end
if ii==3
      vidObj = VideoWriter('peaks3.avi');
end

 vidObj.FrameRate=3;
    open(vidObj);
fpmovie=figure;
    % Create an animation. This dispaly of image 1 is just because there is
    % some visualization bug in the movie and this fixes it.
   protonImgs2=protonImgs(:,:,:,1,:);
   carbonImgs2=carbonImgs(:,:,:,1);
   imagesc(reshape(permute(protonImgs2,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1*1,3]));
   hold on;
   h=imagesc((1:(nVoxelsProtonImg1))-shiftXY,(1:(nSlices*nVoxelsProtonImg1))-shiftXY,reshape(permute(carbonImgs2,[2,1,3,4]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1]));
% end of display to get rid of visualiation bug. 

    axis tight manual
    set(gca,'nextplot','replacechildren');
 if (1) % movie off
    for k = 1:NR
        
          protonImgs2=protonImgs(:,:,:,k,:);
    carbonImgs2=carbonImgs(:,:,:,k);
    shiftXY
       imagesc(reshape(permute(protonImgs2,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1*1,3]));
     
hold on;
h=imagesc((1:(nVoxelsProtonImg1))-shiftXY,(1:(nSlices*nVoxelsProtonImg1))-shiftXY,reshape(permute(carbonImgs2,[2,1,3,4]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1]));
hold off
adata=reshape(permute(carbonImgs2,[2,1,3,4]),[nSlices*nVoxelsProtonImg1,nVoxelsProtonImg1]);
set(h,'AlphaData',adata);
axis equal;
axis off;axis tight;
colorbar;
colormap jet;

caxis([0 1]);
       % Write each frame to the file.
       currFrame = getframe(gcf);
       writeVideo(vidObj,currFrame);
    end
 end% movie off/on
 
    close(vidObj);
Npp=nVoxelsProtonImg;
end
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
tend=length(serieslist);
myimagew=abs(squeeze(allspecies(1,1,:,:)));
myimagel=abs(squeeze(allspecies(tend,3,:,:)));
myimageg=abs(squeeze(allspecies(1,2,:,:)));
% 
% %
% myimagel=magimage;
% myimagew=magimage;
% myimageg=magimage;
figure;imagesc(myimagel);title('choose lactate'); axis off; axis equal; maskl=roipoly();

imagesc(myimageg); title('choose glucose(middle)');  maskg=roipoly();
imagesc(myimageg); title('choose glucose(bowell)');  maskg2=roipoly();
figure;imagesc(myimagew);title('choose water (right)');  maskw=roipoly();
figure;imagesc(myimageg);title('choose tumor on gluc)');  maskt=roipoly();
figure;imagesc(myimageg);title('choose tumor core on gluc)');  maskt11=roipoly();

title('choose noise');  maskn=roipoly();
save ssfpmasks maskg maskg2 maskw maskl maskt maskt11 maskn;
%%


figure;
maxo2=max(max(max(abs(allspecies(:,2,:,:)))));
maxo3=max(max(max(abs(allspecies(:,3,:,:)))));
maxo1=max(max(max(abs(allspecies(:,1,:,:)))));
maxo=[maxo1,maxo2,maxo3];
for ll=1:3,
for tt=1:length(serieslist)
myimagek=abs(squeeze(allspecies(tt,ll,:,:)))/maxo(ll); %peakArea2)

subplot(3,length(serieslist),(ll-1)*length(serieslist) +tt);
imagesc(myimagek);hold on;axis off; axis equal;axis tight;caxis([0,1]);
end
end
%%
for tt=1:length(serieslist)
    
myimagel=abs(squeeze(allspecies(tt,3,:,:))); %peakArea2)

myimageg=abs(squeeze(allspecies(tt,2,:,:))); %peakArea2)

myimagew=abs(squeeze(allspecies(tt,1,:,:))); %peakArea2)


 magimage=abs(imageTE(:,:,5));
myimagew=fliplr(magimage);
myimagel=fliplr(magimage);
myimageg=fliplr(magimage);
figure;
if (1)
for kk=1:5,
% magimage=angle(fliplr((imageTE(:,:,kk))))%measuring mean signal!
        magimage=abs(fliplr((imageTE(:,:,kk))))
    %magimage=angle(fliplr(rot90(imageTE(:,:,kk))))%for display
     %   magimage1=abs(fliplr(rot90(imageTE(:,:,kk))))
    kSigg(kk)=sum(sum(magimage(find(maskg>0))))/sum(sum(maskg));
    %subplot(2,5,kk);imagesc(magimage);axis equal; axis off; colormap gray;
    %subplot(2,5,5+kk);imagesc(magimage1);axis equal; axis off;colormap gray;
    kSigl(kk)=sum(sum(magimage(find(maskl>0))))/sum(sum(maskl));
    kSigw(kk)=sum(sum(magimage(find(maskw>0))))/sum(sum(maskw));
end
%
Siglk=mean(kSigl);
Siggk=mean(kSigg);
Sigwk=mean(kSigw);

end
% imagesc(myimagew); pause(1);
Sigl(tt)=sum(sum(myimagel(find(maskl>0))))/sum(sum(maskl));
Sigg(tt)=sum(sum(myimageg(find(maskg>0))))/sum(sum(maskg));
Sig2(tt)=sum(sum(myimageg(find(maskg2>0))))/sum(sum(maskg2));
Sigw(tt)=sum(sum(myimagew(find(maskw>0))))/sum(sum(maskw));
Sigtg(tt)=sum(sum(myimageg(find(maskt>0))))/sum(sum(maskt));%signal of glucose in what appears to be the rim
Sigtl(tt)=sum(sum(myimageg(find(maskl>0))))/sum(sum(maskl));
Sigt11(tt)=sum(sum(myimageg(find(maskt11>0))))/sum(sum(maskt11));% behavior of glucose whre lactate is prominent
noiseg(tt)=std(myimageg(find(maskn>0)));
noisel(tt)=std(myimagel(find(maskn>0)));
noisew(tt)=std(myimagew(find(maskn>0)));

% noiseg(tt)=1;
% noisel(tt)=1;
% noisew(tt)=1;
Siglmax(tt)=max(max(myimagel(find(maskl>0))))
Siggmax(tt)=max(max(myimageg(find(maskg>0))));
Sigwmax(tt)=max(max(myimagew(find(maskw>0))));
Sig2max(tt)=max(max(myimageg(find(maskg2>0))));
Sigtgmax(tt)=max(max(myimageg(find(maskt>0))));
Sigtlmax(tt)=max(max(myimageg(find(maskl>0))));
Sigt11max(tt)=max(max(myimageg(find(maskt11>0))));
% noise(tt)=std(myimage(find(maskn>0)));
%noise(tt)=1; %remove noise for now
TRvals(tt)=tt;
end
sqrt(5)*Siglk/noisew(tt)
sqrt(5)*Siggk/noisew(tt)
sqrt(5)*Sigwk/noisew(tt)
figure; hold;
plot(TRvals,Sigl./noisel,'g*-'); plot(TRvals,Sigw./noisew,'k*-'); plot(TRvals,Sigg./noiseg,'r*-');plot(TRvals,Sig2./noiseg,'ro-');
xlabel('Time');
ylabel('max Sig');
legend('lactate','water','glucose-kidney','glucose-bowell');
all=[noiseg;noisel;noisew;Sig2;Sig2max;Sigg;Siggmax;Sigl;Siglmax;Sigw;Sigwmax;Sigtg;Sigtgmax; Sigtl;Sigtlmax;Sigt11;Sigt11max]
all=all';
SDg=std(myimageg(find(maskg>0)));
SDl=std(myimagel(find(maskl>0)));
SDw=std(myimagew(find(maskw>0)));

Sigw/noisew
Sigl/noisel
Sigg/noiseg

%%
%measure T2*
imagesc(abs(imageTE(:,:,1)));
maskg=roipoly();
for xx=1:5,
magimage=abs(imageTE(:,:,xx));
myimagete=(magimage);


Sigg(xx)=sum(sum(myimagete(find(maskg>0))))/sum(sum(maskg));


end

[ gT2 , newsig ] =vaTEfit( Sigg,TEs)
title(sprintf('%s%s%f',pathTestDir,'T2*=',gT2(1)));
figure;

plot(TEs,Sigg);legend('water or glucose');

%%
 calfactors=(15/Sigw(1))*[1/(2*2.0),1/(2*3),1]; %mmol%
 %gluocse set at 25mmol/L at first time point
 %water glucose lactate

 
 
 
Concg=calfactors(2)*Sigg;


Concg=calfactors(2)*Sigg;
Concw=calfactors(3)*Sigw;
Concl=calfactors(1)*Sigl;
Concg2=calfactors(2)*Sig2;

figure; hold;
plot(TRvals,Concl,'g*-'); plot(TRvals,Concw,'k*-'); plot(TRvals,Concg,'r*-');plot(TRvals,Concg2,'ro-');
xlabel('Time');
ylabel('max Sig');
legend('lactate','water','glucose-kidney','glucose-bowell');
%%
figure;imagesc(abs(squeeze(imageTE(:,:,1))))
magim=zeros(Nxx,Nxx);
for kk=1:NTEs,
    magim=magim+(squeeze(imageTE(:,:,kk).*conj(imageTE(:,:,kk))));
end
magim=sqrt(magim);
imagesc(abs(magim))
mask=roipoly();

B0map=zeros(Nxx,Nxx);
for ii=1:Nxx,
    for jj=1:Nxx,
        if (mask(ii,jj)==1)
       ydata=squeeze(imageTE(ii,jj,1:2))';
       ydata=ydata;
       xdata=TEs(1:2)*.001;
       xdata=xdata;
      [ a , newsig ] =vaTEB0( ydata,xdata)
      B0map(ii,jj)=a(1);
        end
    end
end
%%
figure; imagesc(B0map);
phasemap=2*pi*(TEs(2)-TEs(1))*.001*B0map;
IM=exp(1i*phasemap);
[phase_unwrapped]=Spottisunwrap(IM);
figure; imagesc(phasemap)
%%
imagesc(abs(phase_unwrapped))
newB0=phase_unwrapped/(2*pi*(TEs(2)-TEs(1))*.001)
colormap jet
imagesc(newB0);colorbar
%to lookat the b0 map...
figure; imagesc(mask.*(angle(outParams.phasemap)/(2*pi*0.00186)));caxis([-200 50])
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


 
