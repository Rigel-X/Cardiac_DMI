  % three frequencies of three species (glucose/water/lactate)
offset=0; %center frequency;
CFmatrix=[130, 390, 480]-offset;
NTEs=5,
TEs=[4,10,16,22,28]; %ms
 i=sqrt(-1);
 for ss=1:3,%for each species

CF1=CFmatrix(ss);

  
for pp=1:NTEs, %for each TE

%wei=wei*exp(-i*(phasematrixx(pp)));
wei=exp(i*2*pi*(TEs(pp)-TEs(midte))*.001*CF1); % account for receiver phase. 

weights(pp,ss)=wei;

end
 end
 
 winv = (pinv(weights));
 
 %signal(x,y)=results(x,y)*weight(x,Y); 
 
 % signal (measured) is 1 x NTes.  
 %results=1 x 3 (the amplitudes of each metabolite)
 %weight= 3 x 5  (related to the phase accmulation for each metabolite at each te).


%imageTEnoB0--images with B0 removed at each TE. 
%load these.

  clear result; clear water;clear glucose;clear lactate;
    [Ny,Nx,dum]=size(imageTEnoB0(:,:,1));
for xx=1:Nx,
    for yy=1:Ny,
       
       signalin= squeeze(imageTEnoB0(round(xx),round(yy),:));
         result =conj(mtimes(winv, signalin)); % trying to invert the matrix...moore penrose pseudo inverse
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

pause(2);% testing
   
 outParams.species(1).amps=water;
 outParams.species(2).amps=glucose;
  outParams.species(3).amps=lactate;
  cd(pathTestDir)
  name=sprintf('%s%d','outparams2',series);
  
save(name, 'outParams');

