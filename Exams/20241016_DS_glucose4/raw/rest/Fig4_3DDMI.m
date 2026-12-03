%%  figure 4. 3D overlay images axial

isusecine = 1;
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790195');
im(:,:,1)=rot90(temp,1);im(:,:,2)=rot90(temp,1);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790514');
im(:,:,3)=rot90(temp,1);im(:,:,4)=rot90(temp,1);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790833');
im(:,:,5)=rot90(temp,1);im(:,:,6)=rot90(temp,1);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40791152');
im(:,:,7)=rot90(temp,1);im(:,:,8)=rot90(temp,1);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40791471');
im(:,:,9)=rot90(temp,1);im(:,:,10)=rot90(temp,1);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40791790');
im(:,:,11)=rot90(temp,1);im(:,:,12)=rot90(temp,1);

% temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790833');
% im=rot90(temp,1);im=repmat(im,[1,1,12]);

figure,imshow(squeeze(im(:,:,5)),[]);

rep = 2;fieldcor=0;
for nslice = 1:12
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
% mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'_noupsamp.mat');
load(mydataname,'outParams');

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

figure(nslice+1),subplot(1,4,1),imshow(brighten(double(squeeze(im(:,:,13-nslice))),0.5), []); hold on;
for Sp2Show = 1:3
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
A = zeros(size(B));A=double(squeeze(im(:,:,13-nslice)));%A(33:96,:)=im;
else
B = B(3*end/8+1:5*end/8,end/4+1:3*end/4);%B = imresize(B,[32,32]);
A=double(squeeze(im(49:80,17:48,nslice)));%A(33:96,:)=im;
end

if removeroi == 1, B = B.*maskn; end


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

figure(nslice+1),subplot(1,4,1+Sp2Show),imshow(brighten(A,0.5), []); hold on;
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
end

%% overlay display correction
nslice = 12; Sp2Show = 3;threshold = 0.6;
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
% mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'_noupsamp.mat');
load(mydataname,'outParams');
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
end
B = B(:,:)/ max(max(B(:,:)));
figure,plot(B(:));B(B>threshold)=threshold;
figure(nslice+1),subplot(1,4,1+Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;


%%  figure 4. 3D overlay images sax

isusecine = 1;rot90n = 1;
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40793836');
im(:,:,1)=rot90(temp,rot90n);im(:,:,2)=rot90(temp,rot90n);im(:,:,3)=rot90(temp,rot90n);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40794155');
im(:,:,4)=rot90(temp,rot90n);im(:,:,5)=rot90(temp,rot90n);im(:,:,6)=rot90(temp,rot90n);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40794474');
im(:,:,7)=rot90(temp,rot90n);im(:,:,8)=rot90(temp,rot90n);im(:,:,9)=rot90(temp,rot90n);
temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40794793');
im(:,:,10)=rot90(temp,rot90n);im(:,:,11)=rot90(temp,rot90n);im(:,:,12)=rot90(temp,rot90n);

% temp = dicomread('F:\CVData\DMI\20241016_DS_glucos4\dcm\06320000\40790833');
% im=rot90(temp,1);im=repmat(im,[1,1,12]);

figure,imshow(squeeze(im(:,:,5)),[]);

rep = 11;fieldcor=0;
for nslice = 1:12
mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
% mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'_noupsamp.mat');
load(mydataname,'outParams');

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

figure(nslice+1),subplot(1,4,1),imshow(brighten(double(squeeze(im(:,:,13-nslice))),0.5), []); hold on;
for Sp2Show = 1:3
B = abs(outParams.species(Sp2Show).amps);
if isusecine == 1
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
A = zeros(size(B));A=double(squeeze(im(:,:,13-nslice)));%A(33:96,:)=im;
else
B = B(3*end/8+1:5*end/8,end/4+1:3*end/4);%B = imresize(B,[32,32]);
A=double(squeeze(im(49:80,17:48,nslice)));%A(33:96,:)=im;
end

if removeroi == 1, B = B.*maskn; end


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

figure(nslice+1),subplot(1,4,1+Sp2Show),imshow(brighten(A,0.5), []); hold on;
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
end

%% overlay display correction
nslice = 6; Sp2Show = 3;threshold = 0.9;

mydataname=sprintf('%s%d%s%d%s%d%s','mydata_',rep,'_',fieldcor,'_slice',nslice,'.mat');
load(mydataname,'outParams');

B = abs(outParams.species(Sp2Show).amps);
B = imresize(B,[384,192]); B = B(97:288,:);% comment this out if using the field map directly as background
A = zeros(size(B));A=double(squeeze(im(:,:,13-nslice)));%A(33:96,:)=im;
A=A-min(A(:)); A=A./max(A(:)); 
A=repmat(A,[1,1,3]);
B = B(:,:)/ max(max(B(:,:)));
figure,plot(B(:));B(B>threshold)=threshold;
figure(nslice+1),subplot(1,4,1+Sp2Show),imshow(brighten(A,0.4), []); hold on;
if scaleint == 1
h = imshow(B(:,:)/ maxint,[0,maxint]);
adata = B(:,:)/maxint;
else
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));
end
set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet;


