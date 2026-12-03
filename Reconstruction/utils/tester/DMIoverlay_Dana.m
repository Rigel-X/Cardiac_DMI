%% overlay two images by Dana Peters


% 
% image(TheGrayscaleImage);
% colormap(gray(256));
% hold on
% image(TheColorImage, 'AlphaData', YourTransparencyData)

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

 