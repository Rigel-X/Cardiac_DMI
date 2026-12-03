%% Run the simulation first, 
% F:\CVCoding\Dixon_messfp\Simulation\DirectRecon_simu.m


% three frequencies of three species (glucose/water/lactate)
lac=1.3; gluc=3.7; wa=4.8;
freq0=18.92; %center frequency;
ppmoff = 4.8;
CFmatrix=[lac, gluc, wa]-ppmoff;
CFmatrix = CFmatrix.*freq0;
NTEs=5;
TEs=[4.29, 10.51, 16.73, 22.95, 29.17]; %ms

for ss=1:3%for each species
    CF1=CFmatrix(ss);
    for pp=1:NTEs %for each TE
        %wei=wei*exp(-i*(phasematrixx(pp)));
%         weights(pp,ss)=exp(1i*2*pi*(TEs(pp)-TEs(3))*.001*CF1).*ssfpresp(ss); % account for receiver phase.
        weights(pp,ss)=exp(1i*2*pi*(TEs(pp))*.001*CF1).*ssfpresp(ss); % account for receiver phase.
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
datanumber = 9;
if removeB0 == 0
    load('rawdata.mat', ['rawdata_',num2str(datanumber)])
    if datanumber == 3,imageTEnoB0 = squeeze(sum(rawdata_3,3));
    elseif datanumber == 4,imageTEnoB0 = squeeze(sum(rawdata_4,3));
    elseif datanumber == 9,imageTEnoB0 = squeeze(sum(rawdata_9,3));
    end
    for nte = 1:5
        imageTEnoB0(:,:,nte) = fft2c(imageTEnoB0(:,:,nte));
    end
else
    load('imageTEnoB0.mat', ['imageTEnoB0_',num2str(datanumber)])
    if datanumber == 3,imageTEnoB0 = imageTEnoB0_3;
    elseif datanumber == 4,imageTEnoB0 = imageTEnoB0_4;
    elseif datanumber == 9,imageTEnoB0 = imageTEnoB0_9;
    end
end
clear result; clear water;clear glucose;clear lactate;
[Nx,Ny,dum]=size(imageTEnoB0);

for nte = 1:dum
    imageTEnoB0(:,:,nte) = squeeze(imageTEnoB0(:,:,nte)).*exp(1i*2*pi*(-8)*TEs(nte)/1000);
end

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
figure; subplot(1,3,1); imagesc(water);title(sprintf('%s%d','water cf=',CFmatrix(3)));axis equal;axis off;axis tight; subplot(1,3,2); axis off;
imagesc(lactate); axis equal;axis tight; title('lactate');axis off;subplot(1,3,3);imagesc(glucose);axis equal;axis tight;title('glucose');axis off;

figure,imshow(cat(2,abs(squeeze(imageTEnoB0(Nx/4+1:3*Nx/4,:,1))),water(Nx/4+1:3*Nx/4,:),lactate(Nx/4+1:3*Nx/4,:),glucose(Nx/4+1:3*Nx/4,:)),[])

% pause(2);% testing
% 
outParams.species(1).amps=water;
outParams.species(2).amps=glucose;
outParams.species(3).amps=lactate;
% 
save(['directrecon_',num2str(datanumber)], 'outParams');

%% overlay images
% figure,imshow(cat(2,abs(squeeze(data.images(Nx/4+1:3*Nx/4,:,1,1,1))),abs(outParams.species(1).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(2).amps(Nx/4+1:3*Nx/4,:)),abs(outParams.species(3).amps(Nx/4+1:3*Nx/4,:))),[])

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
Sp2Show = 2;threshold = 0.5;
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
