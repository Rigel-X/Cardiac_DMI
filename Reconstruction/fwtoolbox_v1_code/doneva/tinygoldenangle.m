
% Golden ratio sparse MRI using tiny golden angles
% Stefan Wundrak
% Jan Paul
% Johannes Ulrici
% Erich Hell
% Margrit?Ann Geibel
% Peter Bernhardt
% Wolfgang Rottbauer
% Volker Rasche
% First published: 07 July 2015

tau=(1+sqrt(5))/2;
N=7;
phi=pi/(tau+N-1);
phig=180/(tau);
angles=phig*[1: 1000];
subangles=angles(1:32);
%subanglesr=
figure;hold;
% dirname='F:\felicia_cinedata\prismaa_20180306_120439358\ne09241990.S018.D500180306\'  
% [header , volume]=dicomvolumegetnew(dirname,1);
load volumecinemovie.mat;
Ntot=256
for j=1:Ntot,
    ax=2*cos(phi*j);
    ay=2*sin(phi*j);
        axm=cos((phi*j+pi));
    aym=sin((phi*j+pi));
   
    quiver(axm,aym, ax,ay)
    pause(0.3);
    j

    phase=floor(i/10)+1;
    BPdata(:,j)=radon(volume(:,:,phase),phi*j),
    
end
vps=32;
for j=1:Ntot,
    iradon(BPdata(j:j+vps,:),[j:j+32]*phi);
