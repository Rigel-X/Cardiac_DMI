
load('mydata_1_0_phase1.mat', 'outParams')
% outParams.species(2).amps(end/4+1:end/4*3,:)=outParams.species(2).amps(end/4+1:end/4*3,:)/3.3;
temp = cat(1,abs(outParams.species(1).amps(end/4+1:end/4*3,:)),abs(outParams.species(2).amps(end/4+1:end/4*3,:)),abs(outParams.species(3).amps(end/4+1:end/4*3,:)));
temp = max(temp(:));
load('mydata_1_0_phase1.mat', 'outParams')
% outParams.species(2).amps(end/4+1:end/4*3,:)=outParams.species(2).amps(end/4+1:end/4*3,:)/3.3;
temp2 = cat(1,abs(outParams.species(1).amps(end/4+1:end/4*3,:)),abs(outParams.species(2).amps(end/4+1:end/4*3,:)),abs(outParams.species(3).amps(end/4+1:end/4*3,:)));
temp2 = max(temp2(:));
temp = max(temp,temp2);
figure,
for fileN = 1:2
    load(['mydata_',num2str(fileN),'_0_phase1.mat'], 'outParams')
    %     outParams.species(2).amps(end/4+1:end/4*3,:)=outParams.species(2).amps(end/4+1:end/4*3,:)/3.3;
    %     temp = cat(1,abs(outParams.species(1).amps(end/4+1:end/4*3,:)),abs(outParams.species(2).amps(end/4+1:end/4*3,:)),abs(outParams.species(3).amps(end/4+1:end/4*3,:)));
    %     temp = max(temp(:));
    specN = size(outParams.species,2);
    for i = 1:specN
        A = double(im); B = abs(outParams.species(i).amps(end/4+1:end/4*3,:));
        B = imresize(B,size(A));
        A=A-min(A(:)); A=A./max(A(:));
        A=repmat(A,[1,1,3]);
        subplot(2,specN,(fileN-1)*specN+i),imshow(brighten(A,0.4), []); hold on;
        
        if max(max(B(:,:)))~=0
            %             h = imshow(B(:,:)/ max(max(B(:,:))), []);
            %             adata = B(:,:) / max(max(B(:,:)));
            
            if fileN == 2 && i == 2
                h = imshow(B(:,:)/ temp, [0,1.4]);
                adata = B(:,:) / temp;
            else
                h = imshow(B(:,:)/ temp, [0,0.9]);
                adata = B(:,:) / temp;
            end
            
            set(h, 'AlphaData', adata);
            axis equal; axis tight; colormap jet%parula;
        end
    end
end