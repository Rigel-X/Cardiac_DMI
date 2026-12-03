load('Img1H.mat', 'im')
im = imresize(im,[256,128]);
img = brighten(im(65:192,:),0.4);
figure,imshow(img,[]),title('draw bottle')
roi = images.roi.AssistedFreehand; draw(roi)
maskroi = createMask(roi); maskroi = 1-maskroi;
img = img.*maskroi;
noise = img(21:32,90:107); 
tmp = repmat(noise,[12,12]);tmp = tmp(1:128,1:128);
img = img + tmp.*(1-maskroi);
figure,imshow(img,[]),title('after removing bottle')

%%
load('waua.mat')
% raw images
ua = 1.5*imresize(squeeze(abs(ua(33:96,:))),2);
wa = imresize(squeeze(abs(wa(33:96,:))),2);
B = cat(2,ua(end/4-10:end/4*3+10,end/4-10:end/4*3+10),wa(end/4-10:end/4*3+10,end/4-10:end/4*3+10));
A = cat(2,img(end/4-10:end/4*3+10,end/4-10:end/4*3+10),img(end/4-10:end/4*3+10,end/4-10:end/4*3+10));

A=A-min(A(:)); A=A./max(A(:));
A=repmat(A,[1,1,3]);

figure,imshow(brighten(A,0.2), []); hold on;

h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;


%  fat channel
ua = 2.5*imresize(squeeze(abs(uafat(33:96,:))),2);
wa = imresize(squeeze(abs(wafat(33:96,:))),2);
B = cat(2,ua(end/4-10:end/4*3+10,end/4-10:end/4*3+10),wa(end/4-10:end/4*3+10,end/4-10:end/4*3+10));
B(B>40)=40;

figure,imshow(brighten(A,0.2), []); hold on;
h = imshow(B(:,:)/ max(max(B(:,:))), []);
adata = B(:,:) / max(max(B(:,:)));

set(h, 'AlphaData', adata);
axis equal; axis tight; colormap jet%parula;

