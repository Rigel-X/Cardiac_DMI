

addBrukerPaths;

% Determine base directory (location of this script)
baseDir = fileparts(mfilename('fullpath'));

% Specify location of test data (5 slices of a kiwi).
pathTestData = fullfile(baseDir,['TestData', filesep, '2', filesep ,'pdata', filesep, '1']);

%% ==== Importing rawData =================================================
%pathTestData='G:\DMIdata\20200227_162548_dp200227_Dphantomb_1_1\51\'
pathTestData='E:\papersandCode\DMIdata\20200305_162339_dp200305b_1_1\22\'
display(['- Importing raw data from ' pathTestData]);

% Create a RawDataObject, importing the test data
rawObj1 = RawDataObject(pathTestData);
NTEs=length(rawObj1.Acqp.ACQ_echo_time);
   
%%

Nxx= rawObj1.Acqp.ACQ_size(1)/2;
Ny=rawObj1.Acqp.ACQ_size(2);

imagesc(log(abs(squeeze((rawObj1.data{1})))));
figure;
data2=zeros(Nxx,Nxx);
TEs=rawObj1.Acqp.ACQ_echo_time;
imageTE=zeros(Nxx,Nxx,NTEs);
fp1=figure;
fp2=figure;
for te=1:NTEs,
    data=rawObj1.data{1}(1,:,te:NTEs:end);
    
    if (Ny<Nxx) %zerofile
         datnew=zeros(Nxx,Nxx);
         datnew(1:Nxx-2,Nxx-Ny+1:Nxx)=data(1,3:Nxx,:);
        
    end
    te
   imageTE(:,:,te)=fftshift(fft2(fftshift(squeeze(datnew))))/1000; 
   if te<7
figure(fp1);subplot(3,2,te); imagesc(squeeze(abs(imageTE(:,:,te))));title(sprintf('%s%f','TE ',TEs(te)));
figure(fp2);subplot(3,2,te); imagesc(squeeze(angle(imageTE(:,:,te))));title(sprintf('%s%f','TE ',TEs(te)));

   end
end




%%
subplot(3,2,6); imagesc(angle(dixonimage6));title(sprintf('%s%f','TE ',TE6));
TEs=[TE1,TE2,TE3,TE4,TE5,TE6];
figure;imagesc(abs(dixonimage1)); mask1=roipoly();

  phase1(1)= mean(angle(dixonimage1(find(mask1>0))));
  phase1(2)= mean(angle(dixonimage2(find(mask1>0))));
  phase1(3)= mean(angle(dixonimage3(find(mask1>0))));
  phase1(4)= mean(angle(dixonimage4(find(mask1>0))));
  phase1(5)= mean(angle(dixonimage5(find(mask1>0))));
  phase1(6)= mean(angle(dixonimage6(find(mask1>0))));
  figure;
  plot(TEs,phase1);
fraction1=zeros(32,32);
fraction2=zeros(32,32);
fraction3=zeros(32,32);
offres=0*fraction3;




%%


NTEu=5; %number of TEs to use.

TEsu=TEs(1:NTEu);

load('kellman_data\mycrazydata.mat')%load data

data.TE=[];
data.TE=TEsu*.001; 
data.images=[];
for te=1:NTEu,
data.images(:,:,1,1,te)=squeeze(imageTE(:,:,te));
end
yy=data.images;
data.images=single(yy);
data.FieldStrength=2.333;%1.5T=63MHz-->98MHz=2.3333T
data.PrecessionIsClockwise=1;
save mydata data;
%call toolbox 
path(path,'C:\Users\Guest\Documents\MATLAB\fwtoolbox_v1_code\fwtoolbox_v1_code\tsao_jiang');
outParams=testHierarchicalIDEAL;
figure;
subplot(1,3,1); imagesc(abs(outParams.species(1).amps));title(sprintf('%s%f','ppm ',outParams.species(1).frequency)); subplot(1,3,2);imagesc(abs(outParams.species(2).amps));title(sprintf('%s%f','ppm ',outParams.species(2).frequency));subplot(1,3,3);imagesc(abs(outParams.species(3).amps));title(sprintf('%s%f','ppm ',outParams.species(3).frequency));
outParams.species
figure;
imagesc(real(outParams.phasemap))

