%% show all three together
ReconNum = [3,4,9];
maxint_i = 0;
for i = 1:3
    load(['mydata_',num2str(ReconNum(i)),'_1_phase1.mat'])
    temp = [abs(outParams.species(1).amps),abs(outParams.species(2).amps),abs(outParams.species(3).amps)];
    max(temp(:))
    maxint_i = max(max(temp(:)),maxint_i);
    maxint = 0.178*maxint_i;
end

isusecine = 1;
if isusecine == 1
    load('im_perp.mat', 'im')
end

for i = 1:3
    load(['mydata_',num2str(ReconNum(i)),'_1_phase1.mat'])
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
        
        A = zeros(size(B));A=double(im);%A(33:96,:)=im;
        C = imfuse(A/max(max(A)),B/max(max(B)),'ColorChannels',[1 2 0]);
        if scaleint == 1
            C = imfuse(A/max(max(A)),B/maxint,'ColorChannels',[1 2 0]);
        end
        
        A=A-min(A(:)); A=A./max(A(:));
        A=repmat(A,[1,1,3]);
        
        figure(i),subplot(1,3,Sp2Show),imshow(brighten(A,0.4), []); hold on;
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
end

%% time variation of 3 species
close all
Nx = 128;
IdealRecon = 1;
if IdealRecon == 1
fieldcor = 1;
load('mydata_3_1_phase1.mat')
if fieldcor == 0; load('mydata_3_0_phase1.mat'), end
combinedImg3 = abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1)));
watImg3 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg3 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
fatImg3 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));
% figure,imshow(cat(2,combinedImg,watImg,fatImg,glcImg),[])

load('mydata_4_1_phase1.mat')
if fieldcor == 0; load('mydata_4_0_phase1.mat'), end
combinedImg4 = abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1)));
watImg4 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg4 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
fatImg4 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));

load('mydata_9_1_phase1.mat')
if fieldcor == 0; load('mydata_9_0_phase1.mat'), end
combinedImg9 = abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1)));
watImg9 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg9 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
fatImg9 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));

figure,imshow(cat(2,combinedImg3,combinedImg4,combinedImg9),[])
else % direct recon
load('directrecon_3.mat')
watImg3 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg3 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));
fatImg3 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
load('directrecon_4.mat')
watImg4 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg4 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));
fatImg4 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
load('directrecon_9.mat')
watImg9 = abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:));
glcImg9 = abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:));
fatImg9 = abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:));
end
figure,imshow(cat(2,watImg3,watImg4,watImg9),[])
figure,imshow(cat(2,glcImg3,glcImg4,glcImg9),[])
figure,imshow(cat(2,fatImg3,fatImg4,fatImg9),[])

Nx = Nx/2;
outParamscom.species(1).amps = cat(2,watImg3(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),watImg4(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),watImg9(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4));
outParamscom.species(2).amps = cat(2,glcImg3(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),glcImg4(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),glcImg9(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4));
outParamscom.species(3).amps = cat(2,fatImg3(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),fatImg4(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4),fatImg9(Nx/4+1:3*Nx/4,Nx/4+1:3*Nx/4));

im = dicomread('F:\CVData\DMI\20240905_SN_glucose3\dcm\29183693');
im = flipud(im);

for Sp2Show = 1:3
    
B = abs(outParamscom.species(Sp2Show).amps);
B(B>maxint) = maxint_i;
B = imresize(B,[192/2,192*3/2]); %B = B(97:288,:);% comment this out if using the field map directly as background

Nxx = 192;
A = zeros(size(B));A=cat(2,double(im(Nxx/4+1:3*Nxx/4,Nxx/4+1:3*Nxx/4)),double(im(Nxx/4+1:3*Nxx/4,Nxx/4+1:3*Nxx/4)),double(im(Nxx/4+1:3*Nxx/4,Nxx/4+1:3*Nxx/4)));%A(33:96,:)=im;

% for ii = 1:3; Ball(:,:,ii) = abs(outParams.species(ii).amps);end
A=A-min(A(:)); A=A./max(A(:)); 
A=repmat(A,[1,1,3]);

figure(4),subplot(3,1,Sp2Show),imshow(brighten(A,0.4), []); hold on;
h = imshow(B(:,:)/ maxint,[0,1]);
adata = B(:,:)/maxint;

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;

end


%%
makenewroi = 0;
if makenewroi == 1
    if IdealRecon == 1
        figure,imshow(brighten(combinedImg3+combinedImg4+combinedImg9,0.4),[])
    else
        figure,imshow(brighten(watImg3+watImg4+watImg9+glcImg3+glcImg4+glcImg9+fatImg3+fatImg4+fatImg9,0.4),[])
    end
    roi = images.roi.AssistedFreehand; draw(roi),maskwater = createMask(roi);
    roi = images.roi.AssistedFreehand; draw(roi),maskgluc = createMask(roi);
    roi = images.roi.AssistedFreehand; draw(roi),maskgluc2 = createMask(roi);
    roi = images.roi.AssistedFreehand; draw(roi),maskfat = createMask(roi);
else
    load('Display_TimeSpecCurveMask.mat')
end

water = [mean(mean(maskwater.*watImg3)),mean(mean(maskwater.*watImg4)),mean(mean(maskwater.*watImg9))]/sum(maskwater(:));
gluc = [mean(mean(maskgluc.*glcImg3)),mean(mean(maskgluc.*glcImg4)),mean(mean(maskgluc.*glcImg9))]/sum(maskgluc(:));
% gluc2 = [mean(mean(maskgluc2.*glcImg3)),mean(mean(maskgluc2.*glcImg4)),mean(mean(maskgluc2.*glcImg9))]/sum(maskgluc2(:));
fat = [mean(mean(maskfat.*fatImg3)),mean(mean(maskfat.*fatImg4)),mean(mean(maskfat.*fatImg9))]/sum(maskfat(:));
% figure,plot(water/mean(water),'-*','LineWidth',2),hold on, plot(gluc/mean(gluc),'-*','LineWidth',2),plot(fat/mean(fat),'-*','LineWidth',2),plot(gluc2/mean(gluc2),'-*','LineWidth',2);legend('water','gluc','fat','stomach gluc')
% figure,plot([3.2,4.2,8.6],water/(water(1)),'-*','LineWidth',2),hold on, plot([3.2,4.2,8.6],gluc/gluc(1),'-*','LineWidth',2),plot([3.2,4.2,8.6],fat/fat(1),'k-*','LineWidth',2);legend('water','gluc','lipid')
figure,plot([3.2,4.2,8.6],water/(water(1)),'-*','LineWidth',2),hold on, plot([3.2,4.2,8.6],gluc/gluc(1),'-*','LineWidth',2),plot([3.2,4.2,8.6],fat/fat(1),'k-*','LineWidth',2);
figure,plot([3.2,4.2,8.6],1000*water,'-*','LineWidth',2),hold on, plot([3.2,4.2,8.6],1000*gluc,'-*','LineWidth',2),plot([3.2,4.2,8.6],1000*fat,'k-*','LineWidth',2);
% plot([3.2,4.2,8.6],gluc2/gluc2(1),'--*','LineWidth',2,'Color',[0.8500,0.3250,0.0980])
% legend('water','gluc','gluc stomach','lipid')
legend('water','gluc','lipid')
% figure,plot(water,'-*','LineWidth',2),hold on, plot(gluc,'-*','LineWidth',2),plot(fat,'-*','LineWidth',2);legend('water','gluc','fat')
xlim([0,10]),grid on,xticks([3.2 4.2 8.6]),xticklabels({'acq1','acq2','acq3'})
set(gcf,'Position',[767   600   416   256])
% ylim([0.85,1.1]),xlim([2.5,9.5])

