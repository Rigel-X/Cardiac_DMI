%  THIS FILE CONTAINS...
%ismrm fat water toolbox fwtoolbox..
%https://www.ismrm.org/workshops/FatWater12/data.htm
%bruker recon code BrukerPVProcessing (from Stefan)
%actual data: July 23 (in vivo) and June 15 phantom
%example data 
%samplecode\fwtoolbox_v1_code\ourdataset.mat



%

close all; 
clear all;


addBrukerPaths;
% Determine base directory (location of this script)




baseDir='C:\Users\Dana Peters\Documents\papersandCode\Matlab\'
%CHANGE THIS!!


%% ==== Importing rawData =================================================
% below are two data sets to try:
%%
%DATA SET 1 PHANTOM
%june 15 phantom data
serieslist=26; %phantom june 15, 15 is me ssfp 13 is csi ---25 is mge (diff fov) 26 is another ssfp with diff carrier
ssfp=1;
pathTestDir=sprintf('%s%s',baseDir,'\samplecode\june15\13\'); 


%no anatomy for this phantom. this is just a random file...
anatomyScanFolder=sprintf('%s%s',baseDir,'\samplecode\dana200723\dana200723\');

anatomyScanIndex=1;
anatomySliceIndex=12;



%%
%DATA SET 2 IN VIVO
%july 23 path  IN VIVO DATA


pathTestDir=sprintf('%s%s',baseDir,'\samplecode\dana200723\dana200723\');
serieslist=[7, 15,17,21,37];
ssfp=1;%these are the ssfp studies, if gre turn ssfp=0;
%serieslist=[8,22,38];% these are gre studies.
serieslist=[37];% can recon all or just some of the data. 

anatomyScanFolder=sprintf('%s%s',baseDir,'\samplecode\dana200723\dana200723\')
anatomyScanIndex=1;
anatomySliceIndex=12;

%%  THIS IS a script to run to reconstruct the data sets 



use3=1; % if use3=0, then only two metabolites are isolated (water and glucose), if use3=1, three metabolites.
%use3=0 is useful for example for the pre injection phase. 

downsample=0; %change to 1 to reduce resolution by 2.
zerofill=1;% zerofill the 32x32 matrix to 64x64
fermifilter=1;% always fermifilter -- a slight filter to reduce gibbs ringing

for tt=1:length(serieslist) %reconstruct an image from each series
    
   % 
    
    series=serieslist(tt);

pathTestData=sprintf('%s%d%s',pathTestDir,series,'\pdata\1\dicom\MRIm1.dcm')
display(['- Importing raw data from ' pathTestData]);

% Create a RawDataObject, importing the test data
rawObj1 = RawDataObject(pathTestData);

%if bssfp multiecho, then get TEs from Qingias newarray 
if ssfp==1
NTEs=length(rawObj1.Method.DelayArrayForTE);
TEs= rawObj1.Method.DelayArrayForTE; 
else
 %if gre multiecho
TEs=rawObj1.Acqp.ACQ_echo_time;%
NTEs=length (TEs);
end


Timestamp{tt}=rawObj1.Acqp.ACQ_time;%The time at which the study happened, important for in vivo

Nxxb= rawObj1.Acqp.ACQ_size(1)/2; %Nx is always 1/2 of the number of frequency encodings acquired. 
Nyb=rawObj1.Acqp.ACQ_size(2);% Ny number of phase-encodings
if (zerofill==1) %zerofilling..
    Nxx=2*Nxxb;
    Ny=2*Nyb;
    pady=Ny/4;
    padx=Nxx/4;
else %or not zerofilling
        Nxx=Nxxb;
    Ny=Nyb;
    pady=0;
    padx=0;
end

   rawObj1.Method.PVM_DigSw  %BW--important to consider for SNR
    rawObj1.Method.PVM_EffSWh;
%imagesc((abs(squeeze((rawObj1.data{1}))))); %look at the full
%kspace.(shows lots of echoes interleaved
figure;

data2=zeros(Nxx,Nxx);
% Slice orientation importnat for merging with anatomy;  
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
 
 
imageTE=zeros(Nxx,Nxx,NTEs);% store individual TE images in this array.
fp1=figure;
fp2=figure;
%this is used to create the fermi filter--for a smooth, very minor
%filtering of kspace data!
p1=1; %hardcoded for Nx=32;
p2=32; %hardcoded for Nx=32;
hnw=2;
for p=1:Nxxb, %the fermi filter
    wl(Nxxb-p+1)=1/(1+exp((p-p2)/hnw)) -1/(1+exp((p-p1)/hnw));
end
%plot(wl);

wll=repmat(wl,Nxxb,1).*repmat(transpose(wl),1,Nxxb); %in kx and ky directions

% end of creation of fermi filter for kspace.

for te=1:NTEs,
    
    data=squeeze(rawObj1.data{1}(1,:,te:NTEs:end));
    if fermifilter==1
        data=data.*wll;
    end
    if downsample==1
       data(1:10,:)=0;% hardcoded!! for Nx=32!! :<
        data(27:32,:)=0;
          data(:,1:Nxxb/4)=0;
        data(:,3*Nxxb/4+1:Nxxb)=0;
    end
    if (zerofill)
         datnew=zeros(Nxx,Nxx);
            datnew1=zeros(Nxx,Nxx);
         datnew1(padx+1:Nxx-2-padx,pady+1:Nxx-pady)=data(2:Nxxb-1,:);
       % Here the kspace isn't centered, so I am centering it... 
             datnew=wshift('2d',datnew1,[2,1]);% did this to center the spectrum.
        
       %figure; imagesc(log(abs(squeeze(datnew))));pause(0.5);% Display kspace make sure its centered.
    end
  
   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
   
   if te<7
figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));

   end
end




midte=floor(NTEs/2)+1;

NTEu=NTEs; %number of TEs to use.

TEsu=TEs(1:NTEu); %This is just in case you want to discard some TEs, just for testing.

%we are using the ISMRM water/fat toolbox, and the data must be uniformly
%formatted
%this is a 
load(sprintf('%s%s',baseDir, '\fwtoolbox_v1_code\ourdataset.mat'));  
%load data
data=ourdataset;% this is just an example data set, to fill in with the current images, tes, etc. 

data.TE=[];% remove old TEs
if ssfp==1
data.TE=(TEsu-TEsu(midte))*.001; %assign current TEs--milisecond.
%I dont think it matters to force middle TE to be 0, but it's correct so I
%do it.

else
    data.TE=(TEsu)*.001; % for gre
end
    
data.images=[];%remove old images from each TE.
figure;
for te=1:NTEu,
data.images(:,:,1,1,te)=squeeze(imageTE(:,:,te));%assin TEs
subplot(1,5,te); imagesc(abs(data.images(:,:,1,1,te)));axis equal;axis off;
end




yy=data.images;

data.images=single(yy);
figure;
imagesc(abs(data.images(:,:,1,1,1)));
%data.FieldStrength=2.3439;
data.FieldStrength=2.333
% or rawObj1.Method.PVM_FrqWork(1)/42.576;  i.e. This isn't the field
% strength but 2H doesn't have the same gyromagnetic ratio that water has
% so this is the effective field strnegth if this were 1H

%2.34;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% 

cd(pathTestDir);
mydataname=sprintf('%s%d%s','mydata_',series,'.mat');%save dataobject
save(mydataname, 'data');
path(path,sprintf('%s%s',baseDir,'fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang'));
%using this software. 

%%% NOTA BENE  these ppms/ and ppmoffs
%are set for series 26, JUNE 15 data (where the lac is at about 2ppm due to offersonance?)
%and the offset was water/glucose.

% FOR IN VIVO  (e.g. July 23 stuff) use lac=1.3ppm, and ppmoff=(gluc-lac)/2+lac
% carrier freq is usually betweeen glucose and lactate.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lac=2% ppm   
lac=1.3;%ppm --CHANGE to 1.3 for in vivo or other phantoms.
wa=4.9%ppm water's ppm offset
gluc=3.9;%ppm glucose ppm offset
ppmoff= (wa-gluc)/2+gluc;%the carrier frequency
%ppmoff=(gluc-lac)/2+lac% change for in vivo.
% carrier freq is usually betweeen glucose and lactate.


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clear algoParams;

   
algoParams.species(1).name = 'water';
algoParams.species(1).frequency =wa-ppmoff;
algoParams.species(1).relAmps = 1;
algoParams.species(2).name = 'glu';
algoParams.species(2).frequency =gluc-ppmoff;
algoParams.species(2).relAmps = 1;
if use3==1
algoParams.species(3).name = 'lactate';
algoParams.species(3).relAmps = 1;
algoParams.species(3).frequency= lac-ppmoff;
end
algoParams.AssumeSinglePeakAsWater=0;%not sure if this works well
algoParams

 [outParams] = testHierarchicalIDEALwithData(mydataname, algoParams);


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
if use3==0 % a placeholder. 
    outParams.species(3).amps=0*outParams.species(2).amps; 
end
subplot(1,4,1); imagesc(abs(outParams.species(1).amps));axis equal; axis off; axis tight;title(sprintf('%s%f','ppm ',outParams.species(1).frequency));% caxis([0,.7*maxi]);
subplot(1,4,2);imagesc(abs(outParams.species(2).amps));axis tight;
axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));%caxis([0,.7*maxi]);
subplot(1,4,3);axis tight;
if use3==1 imagesc(abs(outParams.species(3).amps));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency)); end;
axis equal; axis off;axis tight;%caxis([0,.7*maxi]);
subplot(1,4,4);imagesc(abs(outParams.fiterror));axis equal; axis off;title('fit error');axis tight;



magimage=0*outParams.species(1).amps;
     for te=1:NTEs,
         magimage=magimage+abs((imageTE(:,:,te))).*abs((imageTE(:,:,te)));
         end
magimage=sqrt(magimage);


name=sprintf('%s%d','outparams',series);
save(name, 'outParams');

end% tt  timelist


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
figure; for i=anatomySliceIndex-1:anatomySliceIndex+1, imagesc(rot90(squeeze(img_anat(:,:,i)),-1));title(sprintf('ind %d',i));
    img_anat_rot(:,:,i+2-anatomySliceIndex)=fliplr(rot90(squeeze(img_anat(:,:,i)),-1));  pause(1);  end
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

 clear peakAreaHD0
 
peakAreaHD0(:,:)=abs(squeeze( outParams.species(1).amps)); %water


[Nxx,Nyy,dum]=size(peakAreaHD0);
nVoxels2=Nxx;


           calibrationfactor=[1,1,1]; %no calibration now...
       
%max for this dataset (normalization)
waterlist=ones(30,1);
gluclist=2*ones(30,1);
lactlist=3*ones(30,1);
%    waterlist=[2 1 3 1 1]% rearrange if needed... !you will need to !!
%      gluclist=[1,2,1,2,2]
%      lactlist=[3,3,2,3,3]
% % % 
 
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
  maxforalltime=max(maxoo(:));
  if maxforalltime==0
      maxforalltime=1;end
if (normalizeQuantificationMaps==2)
  maxforalltime=max(maxoo(:));

  calibrationfactor=(1/maxforalltime)*[1 1 1];
end
  if (normalizeQuantificationMaps==1) %This is the best mode, to see the different metabolites evolve.

  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);
%rot90
 img_anat_slice=rot90(img_anat_slice,1);%must orient the anatomy properly
 warning('* Orientation problem fixed (you were lucky)!')

        
        
         
       

       
   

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
    %spatial shift calculation for 13C/1H overlaying--
shiftXY=-0.5*nVoxelsProtonImg/Nxx;
%this shift is important, but I am think needs to be confirmed how
%accurately it works.
fp=figure;
imagesc(reshape(permute(protonImgs,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR,3]));
hold on;
h=imagesc((1:(nVoxelsProtonImg*NR))-shiftXY,(1:(nSlices*nVoxelsProtonImg))-shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));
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