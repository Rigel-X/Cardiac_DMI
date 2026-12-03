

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

close all
clear all
% experiments with Robin and Henk 11.7 and 4T ...
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20211108_090642_DMI_SSFP_1_1A\20211108_090642_DMI_SSFP_1_1\';
ssfp=1;
serieslist=[15]% on 11.7T!!  on water.
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\PhantomStudies_data\20211108_090642_DMI_SSFP_1_1\';
anatomyScanIndex=8;
anatomySliceIndex=1;

%%
close all
clear all
% experiments with Robin and Henk 11.7 and 4T ...
pathTestDir='K:\acetateDMI\march22dmi\'
ssfp=1;
serieslist=[52]% on 11.7T!!  on water.
anatomyScanFolder='K:\acetateDMI\march22dmi\'
anatomyScanIndex=51;
anatomySliceIndex=2;
%%
close all;
clear all;
% experiments with Robin and Henk 11.7 and 4T ...
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\20220620_084416_DMI_SSFP_1_2\';
ssfp=1;
serieslist=[21 22 23]% on 11.7T!!  on water.
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\20220620_084416_DMI_SSFP_1_2\';

anatomyScanIndex=26;
anatomySliceIndex=22;
%%
close all;
clear all;
% experiments with Robin and Henk 11.7 and 4T ...
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\june28dmi\';
ssfp=1;
serieslist=[53]% on 11.7T!!  on water. 48 vs. 62?
serieslist=[57]% 8 reps 64 aves?
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\june28dmi\';

anatomyScanIndex=65;
anatomySliceIndex=22;

%%
close all;
clear all;
% experiments with Robin and Henk 11.7 and 4T ...
pathTestDir='C:\Users\Dana Peters\Documents\papersandCode\20220726_132429_Pancreas_DMI_1_1\';
ssfp=1;

serieslist=[33]% first in vivo study.
anatomyScanFolder='C:\Users\Dana Peters\Documents\papersandCode\20220726_132429_Pancreas_DMI_1_1\';

anatomyScanIndex=28;
anatomySliceIndex=1;



%%
use3=0; %change to zero to just study water/glu
downsample=0; %change to 1 to reduce resolution by 2.
zerofill=1;
singlecoil=1;
ncoils=1;
%ncoils=rawObj1.Acqp.numSelectedReceivers;% cant use haven't opened file yet..
for tt=1:length(serieslist)
    for coil=1:ncoils,
%     if tt<3
%         use3=0;%no lactate in 1st glucose frame. 
%     else use3=1;
   % end
    
    series=serieslist(tt);
%pathTestData='E:\papersandCode\PhantomStudies_data\june15\39\pdata\1\dicom\MRIm1.dcm' 
%in vivo
% pathTestDir='E:\papersandCode\PhantomStudies_data\june15\41\'
pathTestData=sprintf('%s%d%s',pathTestDir,series,'\pdata\1\dicom\MRIm1.dcm')
display(['- Importing raw data from ' pathTestData]);

% Create a RawDataObject, importing the test data
rawObj1 = RawDataObject(pathTestData);

Nreps=rawObj1.Method.PVM_NRepetitions  % num repetitions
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
%imagesc((abs(squeeze((rawObj1.data{1})))));
figure;
if tt==1
imagecoiltt(:,:,:,:,:)=zeros(Nxx,Nxx,1,ncoils, NTEs);
end
data2=zeros(Nxx,Nxx);
repdata=zeros(Nxxb,Nxxb);
data=repdata;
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
    data=0*data;
    for reps=1:Nreps, %optional reps loop, but could be time resolved. 
     repdata=squeeze(rawObj1.data{1}(coil,:,te+NTEs*(reps-1)*Nxxb:NTEs:Nxxb*NTEs+NTEs*(reps-1)*Nxxb));
   % data=squeeze(rawObj1.data{1}(1,:,te:NTEs:64*NTEs));
  data=repdata+data;
    end
    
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
    timedata(tt,:,:,te)=datnew; %store data in time.

   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
   if te==1
       phi=0;%angle(squeeze((imageTE(:,:,1))));
   end
   imagecoilTE(:,:,1,coil,te)=squeeze(imageTE(:,:,te)).*exp(-1i*phi); %fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
  imagecoiltt(:,:,1,coil,te)=imagecoiltt(:,:,1,coil,te)+squeeze(imageTE(:,:,te)).*exp(-1i*phi);
   if te<7
      % figure(fp3);subplot(3,2,te); imagesc(squeeze(log(abs(datnew))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
%figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));
%figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));axis off; title(sprintf('%s%f','TE ',TEs(te)));

   end
   
end  %tes loop
    end %coil loop
%     if singlecoil==1
%  imageTE(:,:,te)= squeeze(imagecoilTE(coil,:,:,te));
%     end
%  if (singlecoil==0)
% for te=1:NTEs,
%     [recon,cmap]=AdaptiveCombine(squeeze(imagecoilTE(:,:,:,te)),0);
%     imageTE(:,:,te)=recon;
% end
%  end
%    

end %end serieslist tt
figure;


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
for coil=1:ncoils,
for te=1:NTEu,
data.images(:,:,1,coil,te)=squeeze(imagecoiltt(:,:,1,coil,te).*mask);
subplot(1,5,te); imagesc(abs(data.images(:,:,1,1,te)));axis equal;axis off;
end

%from readB0data4T
if (0)% remove b0map phase  important!!
%load dwunewfirst4Tx.mat %this has b0 mean removed...  this is 11/18/21 data
%load('C:\Users\Dana Peters\Documents\papersandCode\20220620_084416_DMI_SSFP_1_2\dwunewjune204Tx');

load('C:\Users\Dana Peters\Documents\papersandCode\june28dmi\dwunewjune284Tx.mat');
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
data.images(:,:,1,coil,te)=squeeze(imagecoiltt(:,:,1,coil,te)).*exp(-sqrt(-1)*data.TE(te).*dwunewH2)*power(const,te-1).*power(constoff,te-1);%.*conj(savemap);
%use idealwithnoBnot
%data.images(:,:,1,coil,te)=squeeze(imagecoilTE(:,:,1,coil,te)).*power(savemapi,te-1);
if te<5
imageTEnoB0(:,:,te)=squeeze(imagecoiltt(:,:,1,coil,te)).*exp(-sqrt(-1)*data.TE(te).*dwunewH2).*power(const,te-1);%.*conj(savemap);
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






end


end %coils
if (0)% I think this is to merge things
 mergeglucose=zeros(Nx,Nx);
  mergelactate=zeros(Nx,Nx);
  
for coil=1:ncoils,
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
figure;

yy=data.images;

data.images=single(yy);
figure;
%imagesc(abs(data.images(:,:,1,1,1)));
%data.FieldStrength=2.3439;
data.FieldStrength=2.333*(4/15.2)
% or rawObj1.Method.PVM_FrqWork(1)/42.576; 
%2.34;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;% using this makes the species fit i.e. 4.8 fits water 2.05 fits aceton
%delete('mydata.mat');
cd(pathTestDir);
mydataname=sprintf('%s%d%s','mydata_',series,'.mat');
save(mydataname, 'data');
%path(path,'E:\papersandCode\Matlab\fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang');


wa=4.8
gluc=1.3;
% gluc=3.8;%dms0? 61 hz from water at 4T
% %eltons values
% lac=2.5;% this is dms0 freq



poop=0;% for the poop loop
%for poop=-.3:.05:.3,%:0.1:0.5,
ppmoff=4.8;%eltons value 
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

%in SNR units
figure; imagesc(abs(outParams.species(1).amps));
%maskn=roipoly();save maskn2 maskn;
load maskn2; 
for i=1: nspecies,
    %flipping to get into correct orientation!~!
    %%FLIPLR... REMOVING FLIP LR!!!!
    %outParams.species(i).amps=fliplr(outParams.species(i).amps);
       outParams.species(i).amps=(outParams.species(i).amps);
  stdev(i)=std(outParams.species(1).amps(find(maskn~=0)));
 % maxi(i)=max(max( abs(outParams.species(i).amps)));
  maxi(i)=20;
end
maxo=max(maxi);
 outParams.fiterror=(outParams.fiterror);
if use3==0 % a placeholder. 
    outParams.species(3).amps=0*outParams.species(2).amps; 
end
subplot(1,4,1); imagesc(abs(outParams.species(1).amps/stdev(1)));axis equal; axis off; title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); caxis([0,maxi(1)]);
subplot(1,4,2);imagesc(abs(outParams.species(2).amps/stdev(2))); colormap jet;
axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(2).frequency));caxis([0,maxi(2)]);
subplot(1,4,3);
if use3==1 imagesc(abs(outParams.species(3).amps)/stdev(3));axis equal; axis off;title(sprintf('%s%f','ppm ',outParams.species(3).frequency));caxis([0,maxi(3)]); end;
axis equal; axis off;%caxis([0,1*maxo]);
subplot(1,4,4);imagesc(abs(outParams.fiterror));caxis([0,1*maxo]);axis equal; axis off;title('fit error');
% outParams.species
% figure;


magimage=0*outParams.species(1).amps;
     for te=1:NTEs,
         magimage=magimage+abs((imageTE(:,:,te))).*abs((imageTE(:,:,te)));
         end
magimage=sqrt(magimage);
%imagesc(abs(imageTE(:,:,3)));title('te=0 image');
%end %end poop
figure;

name=sprintf('%s%d','outparams',series);
save(name, 'outParams');
dte=TEs(2)-TEs(1)
%phasemap=exp(i*dte*2*pi*freqmap);
%so therefore freqmap =angle(phasemap)/(dte*2*pi) in hz
freq=angle(outParams.phasemap)/(dte*0.001); %rad hz\

%% 
%crop out 14 central pixels. 

 waterimage=(outParams.species(1).amps(32-6:32+7,32-6:32+7 ));
fatimage=(outParams.species(2).amps(32-6:32+7,32-6:32+7));

figure; hold on; subplot(2,1,1); imagesc(abs(waterimage));axis equal;
subplot(2,1,2);imagesc(abs(fatimage)); axis equal;

%%
%SNR!!
  if (1)  
 figure;
  image1=  abs(outParams.species(1).amps);
imagesc(image1); 
masktop=roipoly();
maskmid=roipoly();
maskbottom=roipoly();
maskn=roipoly();
save('june28masks', 'masktop', 'maskmid', 'maskbottom', 'maskn');
  else
      load june28masks;
  end
    noiseimage=squeeze(data.images(:,:,1,1,te));
stdevall=std(noiseimage(find(maskn.*noiseimage ~=0)))
for mys=1:2,
    image1=  abs(outParams.species(mys).amps);
stdev(mys)=std(image1(find(maskn.*image1 ~=0)))
% snrtop(mys)=(sum(sum(image1.*masktop))/sum(sum(masktop)))/stdev(mys)
% snrmid(mys)=(sum(sum(image1.*maskmid))/sum(sum(maskmid)))/stdev(mys)
% snrbot(mys)=(sum(sum(image1.*maskbottom))/sum(sum(maskbottom)))/stdev(mys)
snrtop(mys)=(max(max(image1.*masktop)))/stdev(mys)
snrmid(mys)=(max(max(image1.*maskmid)))/stdev(mys)
snrbot(mys)=(max(max(image1.*maskbottom)))/stdev(mys)
end
 
%end% tt  timelist  %ended it above

%%

%T2*decay?
figure;
imagesc(abs(imageTE(:,:,2)));
maskwater=roipoly();
 figure;hold;caxis([0, max(max(max(abs(imageTE))))]);colorbar
for i=1:5, imagesc(abs(imageTE(:,:,i)));  pause(2); signa(i)=sum(sum(maskwater.*squeeze(abs(imageTE(:,:,i)))))/sum(sum(maskwater)); 
signal(i)=(max(max(maskwater.*abs(squeeze(imageTE(:,:,i))))));
end
figure; plot(TEs,signal);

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
  if (normalizeQuantificationMaps==1)

  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);
%rot90
 %img_anat_slice=rot90(img_anat_slice,1);
img_anat_slice=flipud(img_anat_slice);
img_anat_slice=fliplr(img_anat_slice);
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
%shiftXY=-16;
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

%just for july 27 22 pancreas natural abaundance dmi study.

clear peakArea2;

normalizeQuantificationMaps=1;%
outlist=serieslist;


nTimes=length(outlist);
% for
%     load(sprintf('%s%d%s','outparams',outlist(tt),'.mat'));

 waterpeakbaseline=1; %glucose, its swapped
 clear peakAreaHD0
 
peakAreaHD0(:,:)=abs(squeeze( waterimage)); %water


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
       if ii==1
        imagexx=waterimage;
       else
      
            imagexx=fatimage;
        end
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
  if (normalizeQuantificationMaps==1)

  calibrationfactor=[1/max(squeeze(maxoo(:,1))),1/max(squeeze(maxoo(:,2))),1/max(squeeze(maxoo(:,3)))];
end
  
img_anat_slice=img_anat(:,:,anatomySliceIndex);
%rot90
 %img_anat_slice=rot90(img_anat_slice,1);
img_anat_slice=flipud(img_anat_slice);
img_anat_slice=fliplr(img_anat_slice);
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
    protonImg=protonImg./(0.40*max(protonImg(:)));%can add scale factor here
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
if ii==1
        peakArea2(:,:)=abs(squeeze( waterimage))*calibrationfactor(ii); %water
else
    peakArea2(:,:)=abs(squeeze( fatimage))*calibrationfactor(ii);
end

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
shiftXY=0.5*nVoxelsProtonImg/Nxx;
%shiftXY=-16;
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

%%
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


 
