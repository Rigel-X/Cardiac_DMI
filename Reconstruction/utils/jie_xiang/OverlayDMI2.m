function  OverlayDMI2(DMIdata,img_anat_slice)


%DMIdata -Nx,Ny x 3 channels DMI data,

%img_anat_slice Nx x Ny x 1 channel


% img_anat_slice=phantom(128);

%imagesc(img_anat_slice);

%mask=roipoly();

%  DMIdata=zeros(128,128,3);

% DMIdata(:,:,1)=double(mask);

%OverlayDMI2(DMIdata,img_anat_slice)

normalizeQuantificationMaps=1;%for alltimes and metabolites

normalizeQuantificationMaps=2; %for all time, for each metabo


 

nTimes=1;

outdata=DMIdata;

for tt=1:nTimes,


maxvalsg(tt)=max(max(squeeze(abs(outdata(:,:,2)))))

    maxvalsw(tt)=max(max(squeeze(abs(outdata(:,:,3)))));

    maxvalsl(tt)=max(max(squeeze(abs(outdata(:,:,1)))));

  

end

[Nxx,Nyy, dum]=size(outdata(:,:,1));

%max for this dataset (normalization)


 %img_anat_slice=rot90(img_anat_slice,1);

% img_anat_slice=flipud(img_anat_slice,1);

        warning('* Orientation problem fixed (you were lucky)!')


               

   maxvalall=max([max(maxvalsg),max(maxvalsw),max(maxvalsl)]);

          

   calibrationfactor=[1/maxvalall,1/maxvalall,1/maxvalall];

    

   %  Needs to be refined.  in terms of shifts for both

   %  anatomy and

   nSlices=1;

   NR=nTimes;


nVoxelsQuantificationMaps=Nxx;

label={'water','glucose','lactate'};

%    for ii=1:3,

%    maxo(ii)=max(max((abs(outdata(:,:,ii)))));

%    end

%  maxForAll=max(maxo);

maxForAll=1;

fp=figure;

for ii=1:3,


for s=1:nSlices

    %read anatomic image

    protonImg=img_anat_slice;

    %making it really square

    nVoxelsProtonImg=size(protonImg,1);

    %protonImg=imresize(protonImg,[nVoxelsProtonImg nVoxelsProtonImg]);

    protonImg=imresize(protonImg,nVoxelsProtonImg/nVoxelsProtonImg(1),'cubic');

    %normalize it and convert it to a full rgb vector

    protonImg=protonImg-min(protonImg(:));

    protonImg=protonImg./max(protonImg(:));

    protonImg=repmat(protonImg,[1,1,3]);

    %max for this slice (normalization)


    for r=1:NR%using this loop for times...

     

        peakArea2=(abs(squeeze(outdata(:,:,ii))));

        peakArea2=(abs(squeeze(outdata(:,:,ii))));% not sure this is write....

        %peakArea2=abs(im1);

        %%%FLIPPPING TO MAKE IT MATCH!!!!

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

                    case 2

                carbonImg=squeeze(peakArea2)*calibrationfactor(ii);

               

                

              case 4

                carbonImg=squeeze(peakArea2)*calibrationfactor/maxForAll;

        end

        %no negative value (!)

        carbonImg(carbonImg<0)=0;

      

        size(carbonImg)

        %resize to proton image size without smoothing effect

        %carbonImg=imresize(carbonImg,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');

        %carbonImgRaw=imresize(carbonImgRaw,[nVoxelsProtonImg nVoxelsProtonImg],'nearest');

        carbonImg=imresize(carbonImg,nVoxelsProtonImg/nVoxelsQuantificationMaps,'nearest');

       %store

        protonImgs(s,:,:,r,:)=protonImg;

        carbonImgs(s,:,:,r)=carbonImg;

       

       

    end

end


%spatial shift calculation for 13C/1H overlaying

shiftXY=2*0.5*nVoxelsProtonImg/Nxx;

shiftXY=0.5*nVoxelsProtonImg/Nxx; % how it was

%shiftXY=0; %WARNING SET THIS TO 0!!! DANA!!!

shiftXY=-1;  xyfac=2;%heuristic shifts 8/20 set 1 data

%shiftXY=-4;  xyfac=3; %7/23 data

subplot(1,3,ii);

imagesc(reshape(permute(protonImgs,[2,1,3,4,5]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR,3]));

hold on;

h=imagesc((1:(nVoxelsProtonImg*NR))-shiftXY,(1:(nSlices*nVoxelsProtonImg))-xyfac*shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));

%h=imagesc((1:(nVoxelsProtonImg*NR))+shiftXY,(1:(nSlices*nVoxelsProtonImg))+shiftXY,reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]));


%hold off

adata=reshape(permute(carbonImgs,[2,1,3,4]),[nSlices*nVoxelsProtonImg,nVoxelsProtonImg*NR]);

set(h,'AlphaData',adata);

axis equal;axis tight;colormap jet;

axis off;

colorbar;

%title(sprintf('%s%s%s%d%s%d','Anatomic overlay for',label{ii},'scale (mMol)=',maxForAll, 'time', tt));

title(sprintf('%s%s','DMI',label{ii}));


 

 end


 

 

 

end