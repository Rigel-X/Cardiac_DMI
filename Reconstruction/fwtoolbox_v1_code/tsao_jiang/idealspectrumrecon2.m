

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
series=15;
ssfp=1;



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
%%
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
for te=1:NTEs,
    data=rawObj1.data{1}(1,:,te:NTEs:end);
    
    if (1)%(Ny<Nxx) %zerofile
         datnew=zeros(Nxx,Nxx);
            datnew1=zeros(Nxx,Nxx);
         datnew1(padx+1:Nxx-2-padx,pady+1:Nxx-pady)=data(1,3:Nxxb,:);
         size(datnew1)
         datnew=wshift('2d',datnew1,[2,1]);% did this to center the spectrum.
        imagesc(log(abs(squeeze(datnew))));pause(0.5);
    end
    te
   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
   
   if te<7
figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));

   end
end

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
data.FieldStrength=2.333;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(pathTestDir);
mydataname=sprintf('%s%d%s','mydata_',series,'.mat');
save(mydataname, 'data');
path(path,'E:\papersandCode\Matlab\fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang');

ppmoff=(4.8-1.3)/2 +1.3;
if (0)
outParams=testHierarchicalIDEAL;


else
algoParams.species(1).name = 'water';
algoParams.species(1).frequency = 4.8-ppmoff;
algoParams.species(1).relAmps = 1;
algoParams.species(2).name = 'fat';
algoParams.species(2).frequency = 3.9-ppmoff;
algoParams.species(2).relAmps = 1;
algoParams.species(3).name = 'lactate';
algoParams.species(3).relAmps = 1;
algoParams.species(3).frequency= 1.3-ppmoff;
algoParams.AssumeSinglePeakAsWater=0;%turn on when needed..
algoParams
 [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);
end

figure;

for i=1:3,
    %flipping to get into correct orientation!~!
    outParams.species(i).amps=fliplr(outParams.species(i).amps);
  maxo(i)=max(max( abs(outParams.species(i).amps)));
end
maxi=max(maxo);
subplot(1,3,1); imagesc(abs(outParams.species(1).amps));axis equal; axis off;caxis([0,.7*maxi]); title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); subplot(1,3,2);imagesc(abs(outParams.species(2).amps));
axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,.7*maxi]);subplot(1,3,3);imagesc(abs(outParams.species(3).amps));axis equal; axis off;caxis([0,.7*maxi]);title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
% outParams.species
% figure;
series=37;
name=sprintf('%s%d','outparams',series);
save(name, 'outParams');
% %call toolbox 
%%

imagesc(real(outParams.phasemap))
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
normalizeQuantificationMaps=4;


outlist=[7,15,21,37];
nTimes=length(outlist);
for tt=1:nTimes,
    load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));
i=1;
peakArea2=squeeze( outParams.species(i).amps);
[Nxx,Nyy]=size(peakArea2);
%max for this dataset (normalization)

peakArea2(1,:,:)=squeeze(abs(peakArea2(1,:,:)));
img_anat_slice=img_anat(:,:,anatomySliceIndex);

 img_anat_slice=rot90(img_anat_slice,1);
        warning('* Orientation problem fixed (you were lucky)!')

        
        
         
       if normalizeQuantificationMaps==4
        C10=max(peakArea2(:)); %max for current water...
        
        calibrationfactor=(10/C10)*[1,1/(2*5.7),1/(2*2.8)]; %mmol%
             % water glucose lactate for ssfp
       else 
           calibrationfactor=[1,1,1];
       end

       
       

    for ii=1:3,
        calii=calibrationfactor(ii);
       outParams.species(ii).amps= outParams.species(ii).amps*calii;
       
    end
    


        
   %  Needs to be refined.  in terms of shifts for both 
   %  anatomy and 
   nSlices=1;
NR=1;

nVoxelsQuantificationMaps=Nxx;
label={'water', 'glucose', 'lactate'};
   for i=1:3,
   maxo(i)=max(max((abs(outParams.species(i).amps))));
   end
 maxForAll=max(maxo);
 
 for ii=1:3,
peakArea2=abs(squeeze(outParams.species(ii).amps)); 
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
    maxForThisSlice=max(squeeze(peakArea2(s,:)));
 
    for r=1:NR
        %normalize the carbon image
        %0=do nothing
        %1=normalize - repetitions (at least one red voxel on each repetitions)
        %2=normalize - slices (at least one red voxel for each slice)
        %3=normalize - all the data (at least one red voxel)
        switch(normalizeQuantificationMaps)
            case 0
                carbonImg=squeeze(peakArea2);
               
            case 1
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
axis equal;
axis off;
colorbar;
title(sprintf('%s%s%s%d%s%d','Anatomic overlay for',label{ii},'scale (mMol)=',maxForAll, 'time', tt));
Npp=nVoxelsProtonImg;

switch(ii)
    case 1
allwater(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;

    case 2
allglucose(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
 case 3 

 alllactate(:,(tt-1)*Npp+1:tt*Npp)=carbonImg;
end
 


 end
 
end